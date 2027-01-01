#!/usr/bin/env python
"""BU3: how much of a CG pair's free energy each spline form carries.

    python py/cg_pair_forms.py --force-field ff_3.0 [--forms F0,F2,F3,F4b] [--pairs LEU-ILE,TRP-TRP] \\
        [--poses 50000] [--out <txt>]

The reference is the pair free energy of `py/cg_pair_dm.py` over the whole relative pose of two framed CG beads.
Each form is a sum of products of one-dimensional spline tables (`upside3.md` 7.4), fitted to that free energy by
relative entropy on half the poses and read on the other half as the fraction of the null model's relative
entropy left; lower is better, and the fitted and held-out halves must agree or the form is overfitting.

    F0   V_iso(r) + A1(cos t1) A2(cos t2) V_ang(r), today's form
    F2   three products, for shapes one product cannot make
    F3   four products, each with the twist between the two bead directions
    F4b  eight products, each with the twist and both azimuths, so the six coordinates of the pose are all
         present

A trailing `b` means every angular table is bounded in [-1, 1] through its coefficients, which a cubic
B-spline cannot leave, so no product can exceed its own radial table. That is a pure gauge fix and not a
restriction: any product `A1 A2 V` equals `(A1/m1) (A2/m2) (m1 m2 V)`, so the bounded and unbounded forms span
the same functions. What it removes is the fit's escape route. An unbounded fit can make an angular table huge
at an angle that is rare at some radius while its radial table stays moderate, and the result is a deep well
at a pose the fit never saw: unbounded F3 left 11.2 of the null model held-out on TRP-ILE against 0.11 fitted,
and unbounded F0, today's engine form, left 1500 on GLU-TRP against 0.27. Every table built for use is
therefore fitted bounded, at no runtime cost, since the engine reads coefficients and does not care about
their range.

The form a pair gets is the user's decision against a threshold fixed before the data (BU1); this script
measures, it does not choose.
"""

import argparse
import math
from pathlib import Path
from typing import Dict, List, NamedTuple, Sequence, Tuple

import numpy as np
import torch

from cg_pair_dm import (
    dry_martini_pair_params,
    pair_cutoff_nm,
    pair_free_energy_kj_mol,
    most_probable_state,
    pose_coordinates,
    radial_free_energy_kj_mol,
    random_poses,
    state_models,
)
from sidechain_cg import ANGSTROM_TO_NM
from upside_units import DRY_MARTINI_TEMPERATURE_K, energy_conversion_kj_per_eup, temperature_up

torch.set_default_dtype(torch.float64)

# The engine's spline conventions (`src/spline.h`, `src/bead_interaction.h`). The tables a form is made of are
# the engine's own splines, not an approximation of them, so a fitted residual is the residual the engine will
# have and the fitted coefficients are what the h5 holds.
KNOT_SPACING_ANG = 0.7
COSINE_COEFFICIENTS = 15
AZIMUTH_COEFFICIENTS = 12
# The products each form sums, and which coordinates their angular tables span.
FORM_PRODUCTS = {"F0": 1, "F2": 3, "F3": 4, "F0b": 1, "F2b": 3, "F3b": 4, "F4b": 8}
FORM_USES_TWIST = {"F0": False, "F2": False, "F3": True,
                   "F0b": False, "F2b": False, "F3b": True, "F4b": True}
FORM_USES_AZIMUTH = {"F0": False, "F2": False, "F3": False,
                     "F0b": False, "F2b": False, "F3b": False, "F4b": True}
FORM_BOUNDS_ANGULAR = {"F0": False, "F2": False, "F3": False,
                       "F0b": True, "F2b": True, "F3b": True, "F4b": True}
# The pairs of the geometric screen (`upside3.md` 7.4), which span it from the rigid small side chains to the
# ones whose plane turns most against their bead direction.
SMOOTHNESS_WEIGHTS = (0.0, 1e-4, 1e-3, 1e-2)
SCREEN_PAIRS = (("VAL", "LEU"), ("LEU", "ILE"), ("PHE", "PHE"), ("TYR", "LEU"), ("TRP", "ILE"),
                ("TRP", "TRP"), ("ARG", "LEU"), ("ARG", "PHE"), ("LYS", "VAL"), ("MET", "LEU"))


def cardinal_cubic_basis(x: np.ndarray, count: int) -> torch.Tensor:
    """Design matrix of the engine's uniform cubic B-spline: coefficient `j` is the cardinal cubic B-spline
    centred at `x = j`, and the spline is defined for `x` in [1, count - 2].

    This is `deBoor_value_and_deriv` in `src/spline.h` written as a matrix. The centres follow from the two
    clamp formulas beside it, which read `(c[0] + 4 c[1] + c[2]) / 6` at `x = 1` and the same over the last
    three at `x = count - 2`: those are the cardinal basis at a knot, so centre `j` sits at `x = j`.
    """
    offset = np.abs(x[:, None] - np.arange(count)[None, :])
    value = np.where(offset < 1.0, 2.0 / 3.0 - offset ** 2 + offset ** 3 / 2.0,
                     np.where(offset < 2.0, (2.0 - np.clip(offset, None, 2.0)) ** 3 / 6.0, 0.0))
    return torch.tensor(value)


def core_envelope(distance_ang: np.ndarray) -> np.ndarray:
    """`x^2 (3 - 2x)` below the first knot and 1 at or beyond it, `x = r / KNOT_SPACING_ANG`.

    The radial spline is clamped flat below its first knot, and the left end condition `c[0] = c[2]` fixes
    the slope there rather than the value. A product term is a radial amplitude times a function of the
    unit vector between the beads, so a constant amplitude times a direction-dependent factor has no limit
    at `r = 0`: the unit vector's Cartesian derivative is `(I - n n^T) / r` and the tangential force grows
    as `1/r`. Measured on the built tables that reaches 69,212 E_up/A at 0.1 A on HIS5-ILE0
    (`upside4/findings.md` 4.20).

    This is the envelope `src/bead_interaction.h` already applies to its angular-weighted term, meeting the
    clamp's value and zero slope at `x = 1`. It belongs to the form rather than to the kernel: a kernel
    that damped what the file does not would disagree with the table it reads, and the gate would then
    measure something the simulation does not feel.

    What it multiplies is each product's deviation from its own angular mean, not the product
    (`form_energy`), because the gauge's offset is folded back in coefficient space and damping the whole
    product would leave that fold-back unpaid below the knot, up to 2,654 E_up on HIS5-ILE0.
    """
    x = np.asarray(distance_ang, dtype=float) / KNOT_SPACING_ANG
    return np.where(x < 1.0, x * x * (3.0 - 2.0 * x), 1.0)


class RadialSpline(NamedTuple):
    """A radial table of the engine's, zero in value and slope at `cutoff_ang` and, when `start_ang` is
    given, identically zero below it.

    The outer end is physics: the pair free energy is zero at and past the cutoff by construction, since no
    bead pair of any conformer or orientation is then within dry MARTINI's 1.2 nm. The engine clamps the
    spline flat outside [0.7 A, cutoff], so the condition is on the last three coefficients, and the shipped
    ff2.1 tables carry it exactly: `c[-1] = c[-3]` makes the slope vanish and `c[-2] = -c[-3]/2` the value.
    Tying them rather than zeroing them is what keeps the table's full range, and it also fixes the additive
    constant the relative-entropy fit would otherwise leave free. The left clamp needs `c[0] = c[2]` for a
    continuous derivative, which the shipped tables also carry.

    `start_ang` zeroes every coefficient whose support reaches below it, which holds the table at exactly
    zero there inside the spline rather than by multiplying in a switch, so the handover is C2 with nothing
    extra for the engine to evaluate.
    """

    cutoff_ang: float
    start_ang: float = 0.0

    @property
    def coefficient_count(self) -> int:
        """What the engine stores. The engine's cutoff is `(count - 2) x KNOT_SPACING`."""
        count = round(self.cutoff_ang / KNOT_SPACING_ANG) + 2
        if abs((count - 2) * KNOT_SPACING_ANG - self.cutoff_ang) > 1e-9:
            raise ValueError("a cutoff of %.4f A is not a multiple of the %.2f A knot spacing"
                             % (self.cutoff_ang, KNOT_SPACING_ANG))
        return count

    @property
    def first_free(self) -> int:
        """The first coefficient the fit may move. A centre at `j` has support `(j - 2, j + 2)` in units of
        the knot spacing, so the table is zero below `start_ang` once every centre reaching there is."""
        return 0 if self.start_ang <= 0.0 else int(math.ceil(self.start_ang / KNOT_SPACING_ANG)) + 2

    @property
    def free_count(self) -> int:
        """Two coefficients are fixed by the cutoff's end condition, and one more by the left clamp's when
        the table runs all the way in."""
        count = self.coefficient_count - 2 - self.first_free - (self.start_ang <= 0.0)
        if count < 1:
            raise ValueError("a radial table from %.2f to %.2f A has no free coefficient at %.2f A spacing"
                             % (self.start_ang, self.cutoff_ang, KNOT_SPACING_ANG))
        return count

    def coefficients(self, free: torch.Tensor) -> torch.Tensor:
        """The engine's coefficients from the parameters the fit moves."""
        head = torch.zeros(self.first_free, dtype=free.dtype)
        body = free if self.start_ang > 0.0 else torch.cat([free[:2], free[:1], free[2:]])
        return torch.cat([head, body, torch.stack([-body[-1] / 2.0, body[-1]])])

    @property
    def transform(self) -> torch.Tensor:
        """The (coefficient_count, free_count) matrix of `coefficients`, which is linear in its argument."""
        return torch.stack([self.coefficients(row) for row in torch.eye(self.free_count)], 1)

    def design(self, distance_ang: np.ndarray) -> torch.Tensor:
        count = self.coefficient_count
        x = np.clip(distance_ang / KNOT_SPACING_ANG, 1.0, count - 2)
        return cardinal_cubic_basis(x, count) @ self.transform


class CosineSpline(NamedTuple):
    """An angular table of the engine's, over the cosine of an angle between unit vectors.

    `angular_coord` in `src/bead_interaction.h` maps the cosine to `x = (cos + 1) (count - 3) / 2 + 1`, so
    [-1, 1] covers exactly the spline's domain [1, count - 2] and every coefficient is free.
    """

    coefficient_count: int = COSINE_COEFFICIENTS

    @property
    def free_count(self) -> int:
        return self.coefficient_count

    def coefficients(self, free: torch.Tensor) -> torch.Tensor:
        return free

    def design(self, cosine: np.ndarray) -> torch.Tensor:
        count = self.coefficient_count
        return cardinal_cubic_basis(np.clip(cosine, -1.0, 1.0) * (count - 3) / 2.0 + (count - 1) / 2.0, count)

    @property
    def mean_weight(self) -> torch.Tensor:
        """`w` with `w . c` the table's mean over a uniform cosine, which fixes the gauge."""
        return self.design(np.linspace(-1.0, 1.0, 4001)).mean(0)


class AzimuthSpline(NamedTuple):
    """A periodic table over an azimuth on [-pi, pi), which F4b adds and the engine does not yet have."""

    coefficient_count: int = AZIMUTH_COEFFICIENTS

    @property
    def free_count(self) -> int:
        return self.coefficient_count

    def coefficients(self, free: torch.Tensor) -> torch.Tensor:
        return free

    def design(self, angle: np.ndarray) -> torch.Tensor:
        count = self.coefficient_count
        scaled = (angle + np.pi) * count / (2.0 * np.pi)
        index = np.floor(scaled).astype(int)
        t = scaled - index
        weight = np.stack([(1 - t) ** 3, 3 * t ** 3 - 6 * t ** 2 + 4,
                           -3 * t ** 3 + 3 * t ** 2 + 3 * t + 1, t ** 3], 1) / 6.0
        matrix = np.zeros((len(angle), count))
        for k in range(4):
            np.add.at(matrix, (np.arange(len(angle)), (index + k - 1) % count), weight[:, k])
        return torch.tensor(matrix)

    @property
    def mean_weight(self) -> torch.Tensor:
        """`w . c` is the mean of the damped azimuth factor of `angular_design` over the azimuth, which is
        the table's own mean `P_bar` at every polar angle, not just on average over the sphere. The periodic
        cubic B-splines are a partition of unity on a uniform knot vector, so that mean is the mean of the
        coefficients."""
        return torch.full((self.coefficient_count,), 1.0 / self.coefficient_count)


def grid_cutoff_ang(reach_ang: float) -> float:
    """The smallest cutoff on the engine's knot grid that covers `reach_ang`."""
    return KNOT_SPACING_ANG * math.ceil(reach_ang / KNOT_SPACING_ANG - 1e-9)


# Each angular table, the pose coordinate it reads, and the polar cosine that damps it at the poles.
ANGULAR_TABLES = {
    "polar_a": (CosineSpline(), "cos_polar_a", None),
    "polar_b": (CosineSpline(), "cos_polar_b", None),
    "twist": (CosineSpline(), "cos_twist", None),
    "azimuth_a": (AzimuthSpline(), "azimuth_a", "cos_polar_a"),
    "azimuth_b": (AzimuthSpline(), "azimuth_b", "cos_polar_b"),
}
# A cosine table's mean weight costs a 4001-row design to build and never changes, and both `product_mean`
# and `stored_table_energy` want it once per product per call. The engine precomputes the same vectors at
# load for the same reason.
ANGULAR_MEAN_WEIGHT = {name: table.mean_weight for name, (table, _, _) in ANGULAR_TABLES.items()}


def angular_design(name: str, coordinates: Dict[str, np.ndarray]) -> torch.Tensor:
    """One angular table's design matrix, with an azimuth's damped to zero at its own poles.

    An azimuth is the angle of the line about a bead's direction, so at `cos_polar = +-1` the line is the
    axis and the angle does not exist: `arctan2` there is the ratio of two vanishing components, and its
    Cartesian gradient grows as `1/sin(theta)`. An undamped azimuth table therefore gives one geometry many
    energies and an unbounded force. Measured on the first build's F4b tables at `cos_polar_a = +1` and
    3.5 A, sweeping the azimuth moved the energy by 20.8 kT on PHE0-PHE0 and 8.6 kT on TRP0-TRP0.

    What has to vanish at the pole is the azimuth's *variation*, not the azimuth factor itself. Damping the
    whole factor by `sin^2(theta)` sends every one of F4b's eight products to zero at `cos_polar = +-1`,
    leaving `V_iso(r)` alone to carry both a tip-facing and a backbone-facing approach: F4b then stops
    being a superset of F0b, which keeps `A1(+1) != A1(-1)`. Measured, that cost every one of the 31 state
    pairs built both ways, held-out relative entropy by a median of 0.078 and RMS by 0.058 kT
    (ARG-TYR 0,2 from 0.222 to 0.382).

    Damping toward the table's own mean instead,

        f(theta, phi) = cos^2(theta) P_bar + sin^2(theta) P(phi),    P_bar = mean(P),

    keeps the whole polar dependence: at the pole `f` is the constant `P_bar`, so the product still carries
    `A1(cos_polar)`, while the azimuth's derivative enters as `sin^2(theta) dP/dphi` against a Cartesian
    gradient growing as `1/sin(theta)`, which leaves `O(sin(theta))` and vanishes. It costs no coefficient,
    it stays inside [-1, 1] because it is a convex combination of `P_bar` and `P(phi)` and both are, and it
    makes the gauge exact: averaging `f` over the azimuth alone gives `P_bar` at every polar angle, so a
    product's mean factorises whatever measure the polar coordinate carries.
    """
    table, coordinate, pole = ANGULAR_TABLES[name]
    design = table.design(np.asarray(coordinates[coordinate]))
    if pole is None:
        return design
    squared = torch.tensor(np.clip(np.asarray(coordinates[pole]), -1.0, 1.0) ** 2)[:, None]
    return (1.0 - squared) * design + squared / table.coefficient_count


def angular_names(form: str) -> List[str]:
    """The angular tables one of the form's products holds, in the order `form_energy` reads them."""
    names = ["polar_a", "polar_b"]
    if FORM_USES_TWIST[form]:
        names.append("twist")
    if FORM_USES_AZIMUTH[form]:
        names += ["azimuth_a", "azimuth_b"]
    return names


def form_splines(form: str, radial: RadialSpline) -> Dict[str, object]:
    """Every table the form holds, in the order `form_energy` reads them."""
    tables = {"radial": radial}
    tables.update({name: ANGULAR_TABLES[name][0] for name in angular_names(form)})
    return tables


def pose_features(coordinates: Dict[str, np.ndarray], radial: RadialSpline) -> Dict[str, torch.Tensor]:
    """The design matrices each form's tables read, from the six pose coordinates."""
    distance_ang = np.asarray(coordinates["distance_nm"]) / ANGSTROM_TO_NM
    features = {"radial": radial.design(distance_ang), "core": torch.tensor(core_envelope(distance_ang))}
    for name in ANGULAR_TABLES:
        features[name] = angular_design(name, coordinates)
    return features


def stored_table_energy(form: str, coefficients: np.ndarray, radial: RadialSpline,
                        coordinates: Dict[str, np.ndarray]) -> np.ndarray:
    """The energy a stored table gives at each pose, read from the coefficients the h5 holds.

    `form_energy` reads the parameters the fit moves, through a design matrix that folds in the radial end
    conditions; this reads what `fitted_coefficients` wrote, through the plain spline basis, which is what
    the engine will do. The two agree to rounding, and that equality is what makes the gate a check on the
    file rather than on the fit.

    The energy comes back in whatever unit the stored radial coefficients carry, E_up for a built file,
    because the form is linear in them and the angular tables are dimensionless.
    """
    tables = form_splines(form, radial)
    count = radial.coefficient_count
    distance = np.asarray(coordinates["distance_nm"]) / ANGSTROM_TO_NM
    basis = cardinal_cubic_basis(np.clip(distance / KNOT_SPACING_ANG, 1.0, count - 2), count).cpu().numpy()
    angular = {name: angular_design(name, coordinates).cpu().numpy() for name in list(tables)[1:]}
    envelope = core_envelope(distance)

    value = basis @ coefficients[:count]
    offset = count
    for _ in range(FORM_PRODUCTS[form]):
        amplitude = basis @ coefficients[offset:offset + count]
        offset += count
        factor = np.ones(len(distance))
        mean = 1.0
        for name, design in angular.items():
            width = tables[name].coefficient_count
            block = coefficients[offset:offset + width]
            factor = factor * (design @ block)
            mean = mean * float(ANGULAR_MEAN_WEIGHT[name].cpu().numpy() @ block)
            offset += width
        # The gauge's offset is folded into the isotropic table in coefficient space, so what the envelope
        # may damp is the product's deviation from its own mean: this collapses to that fold-back plus
        # `envelope * amplitude * (factor - mean)`, exactly the fitted form (`core_envelope`).
        value = value + amplitude * (envelope * factor + (1.0 - envelope) * mean)
    if offset != len(coefficients):
        raise ValueError("%s reads %d coefficients, not the %d stored" % (form, offset, len(coefficients)))
    return value


def free_parameter_count(form: str, radial: RadialSpline, exchange_symmetric: bool = False) -> int:
    """The numbers the fit moves, which is fewer than the engine stores: the radial tables' end conditions
    are constraints, not parameters, and an exchange-symmetric pair shares each table with its partner."""
    tables = form_splines(form, radial)
    paired = exchange_symmetric and not FORM_PRODUCTS[form] % 2
    shared = ("polar_b", "azimuth_b") if exchange_symmetric and not paired else ()
    per_product = sum(table.free_count for name, table in tables.items()
                      if name != "radial" and name not in shared)
    products = FORM_PRODUCTS[form] // 2 if paired else FORM_PRODUCTS[form]
    return radial.free_count + products * (radial.free_count + per_product)


def stored_coefficient_count(form: str, radial: RadialSpline) -> int:
    """The numbers the h5 holds and the engine reads."""
    per_product = sum(table.coefficient_count for table in form_splines(form, radial).values())
    return radial.coefficient_count + FORM_PRODUCTS[form] * per_product


def radial_coefficient_slices(form: str, radial: RadialSpline) -> List[slice]:
    """Where the radial tables sit in the stored vector, which is where its energy unit lives.

    The angular tables are dimensionless and bounded in [-1, 1]; only the radial ones carry kT or E_up. A
    conversion applied to the whole vector instead corrupts every product, because the form is cubic in a
    uniform scaling of its coefficients and linear only in the radial ones: `E(lambda c)` is
    `lambda V_iso + lambda^3 V_prd A1 A2` for F0b and `lambda V_iso + lambda^6 ...` for F4b's six-table
    products, against the `lambda E` intended.
    """
    count = radial.coefficient_count
    angular = sum(table.coefficient_count for name, table in form_splines(form, radial).items()
                  if name != "radial")
    slices = [slice(0, count)]
    offset = count
    for _ in range(FORM_PRODUCTS[form]):
        slices.append(slice(offset, offset + count))
        offset += count + angular
    if offset != stored_coefficient_count(form, radial):
        raise ValueError("%s has %d coefficients, not the %d the slices cover" %
                         (form, stored_coefficient_count(form, radial), offset))
    return slices


def product_mean(form: str, product: List[torch.Tensor]) -> torch.Tensor:
    """The mean of one product's angular factor over the fixed reference measure of each of its tables.

    This is the gauge. `V_iso + V_prd A1 A2` is degenerate wherever the angular factor is constant over the
    poses: adding `t A1 A2` to the isotropic table and subtracting `t` from the product's leaves every energy
    alone, so the objective has an exactly flat direction and nothing stops the fit from walking along it.
    The first build walked to `V_iso = +248,601 E_up` against `V_ang = -144,581` on ASN4-HIS3, with 60 bead
    pairs past 1,000 E_up, which float32 cannot hold as a difference and which makes the energy wildly
    sensitive to the angular factor anywhere it drifts from that constant.

    Fitting `V_iso + V_prd (A1 A2 - <A1 A2>)` instead removes the direction without removing a single
    function from the family: the offset is folded back into the isotropic table at storage, so the engine
    reads the same form it always did. A constant angular factor now makes the product term identically zero
    rather than free, so its radial table keeps the small value it started at instead of growing without
    bound. An L2 penalty was tried first and is the wrong instrument: it trades fit quality against
    magnitude, and at a weight large enough to matter it moved the fitted energy by 0.85 kT.
    """
    bound = torch.tanh if FORM_BOUNDS_ANGULAR[form] else (lambda x: x)
    mean = torch.ones((), dtype=product[0].dtype)
    for name, free in zip(angular_names(form), product[1:]):
        mean = mean * (ANGULAR_MEAN_WEIGHT[name].to(free.device) @ bound(free))
    return mean


def form_energy(form: str, params: List[List[torch.Tensor]], features, index) -> torch.Tensor:
    """The form's energy (kT) at the given poses: an isotropic radial table plus its products, each product
    read against its own angular mean so the two are not redundant (`product_mean`), and each deviation
    from that mean damped to zero inside the first knot (`core_envelope`)."""
    bound = torch.tanh if FORM_BOUNDS_ANGULAR[form] else (lambda x: x)
    value = features["radial"][index] @ params[0][0]
    for product in params[1:]:
        angular = (features["polar_a"][index] @ bound(product[1])) \
            * (features["polar_b"][index] @ bound(product[2]))
        if FORM_USES_TWIST[form]:
            angular = angular * (features["twist"][index] @ bound(product[3]))
        if FORM_USES_AZIMUTH[form]:
            angular = angular * (features["azimuth_a"][index] @ bound(product[4])) \
                              * (features["azimuth_b"][index] @ bound(product[5]))
        value = value + features["core"][index] * (features["radial"][index] @ product[0]) \
            * (angular - product_mean(form, product))
    return value


def _initial_parameters(form, radial, rng, previous=None, previous_form=None,
                        exchange_symmetric=False):
    """Tables start where the poorer form ended, its added products small, so each step up the ladder can only
    improve on the one below. An all-zero start cannot be used: a product of zero tables has zero gradient.

    A bounded form stores the pre-image of its angular tables under tanh, so carrying a fit across the bound
    means mapping through it: an unbounded parent's angular table is rescaled into [-1, 1] with the scale it
    loses moved into the product's radial table, and a bounded parent read by an unbounded child is passed
    through tanh.

    `exchange_symmetric` makes the form's energy invariant under swapping the two beads, which a pair of
    identical beads requires: they carry no labels, so `E(i,j)` must equal `E(j,i)`. How it does that
    depends on how many products the form has, and `_tie_exchange` says why.
    """
    n_radial = radial.free_count
    bounded = FORM_BOUNDS_ANGULAR[form]
    parent_bounded = bool(previous_form) and FORM_BOUNDS_ANGULAR[previous_form]
    noise = lambda n, s: s * torch.tensor(rng.standard_normal(n))
    unit = (lambda n: torch.full((n,), math.atanh(0.99))) if bounded else (lambda n: torch.ones(n))

    params = [[previous[0][0].detach().clone() if previous else torch.zeros(n_radial)]]
    for k in range(FORM_PRODUCTS[form]):
        carried = previous is not None and k < len(previous) - 1
        if carried:
            product = [x.detach().clone() for x in previous[1 + k]]
            if bounded and not parent_bounded:
                scale = [float(x.abs().max()) for x in product[1:]]
                for j, size in enumerate(scale):
                    product[1 + j] = torch.atanh(torch.clamp(product[1 + j] / size, -0.99, 0.99))
                product[0] = product[0] * float(np.prod(scale))
            elif parent_bounded and not bounded:
                product[1:] = [torch.tanh(x) for x in product[1:]]
        else:
            product = [noise(n_radial, 0.01), unit(COSINE_COEFFICIENTS) + noise(COSINE_COEFFICIENTS, 0.3),
                       unit(COSINE_COEFFICIENTS) + noise(COSINE_COEFFICIENTS, 0.3)]
        while FORM_USES_TWIST[form] and len(product) < 4:
            product.append(unit(COSINE_COEFFICIENTS) if carried else
                           unit(COSINE_COEFFICIENTS) + noise(COSINE_COEFFICIENTS, 0.3))
        while FORM_USES_AZIMUTH[form] and len(product) < 6:
            product.append(unit(AZIMUTH_COEFFICIENTS) if carried else
                           unit(AZIMUTH_COEFFICIENTS) + noise(AZIMUTH_COEFFICIENTS, 0.3))
        product = product[: 6 if FORM_USES_AZIMUTH[form] else (4 if FORM_USES_TWIST[form] else 3)]
        params.append(product)
    if exchange_symmetric:
        _tie_exchange(form, params)
    for table in free_tables(params):
        table.requires_grad_()
    return params


def _tie_exchange(form: str, params) -> None:
    """Make the form's energy invariant under exchanging the two beads, in the way its product count allows.

    With an odd number of products the only way is to give each product one tensor for both of its polar
    tables and one for both of its azimuths, so every product is separately symmetric. With an even number
    there is a better way: pair them, so product `2m+1` is product `2m` read with the beads exchanged. The
    pair shares one radial and one twist table, both already symmetric in the two beads, and product `2m+1`
    holds product `2m`'s polar and azimuth tables in the opposite slots. Since the pose coordinates
    themselves exchange, `cos_polar_a` with `cos_polar_b` and `azimuth_a` with `azimuth_b`, each half of the
    pair maps onto the other and their sum is invariant while neither half need be.

    Why that matters: tying inside a product forbids a single product from carrying a T-shaped dimer, one
    ring face-on and the other edge-on, together with its mirror, which is the arrangement two aromatics
    actually take. The cost was measured on the 2026-12-30 build, where only the diagonal state pairs are
    fitted this way: every diagonal pair of PHE-PHE, TYR-TYR, HIS-HIS and TRP-TRP came out worse than every
    off-diagonal pair of the same residue pair, HIS-HIS at 0.199-0.238 of null against 0.098-0.126 with no
    overlap at all (`findings.md` 4.18).

    The stored vector is unchanged: all of the form's products are still written out, product `2m+1`
    carrying product `2m`'s tables in the swapped slots, so the engine reads a plain table of the form's own
    width and needs no knowledge of the pairing to evaluate it. What the engine does need is a compatibility
    check that accepts this structure rather than demanding each product's two angular blocks be equal.
    """
    products = params[1:]
    if len(products) % 2:
        for product in products:
            product[2] = product[1]
            if FORM_USES_AZIMUTH[form]:
                product[5] = product[4]
        return
    for m in range(0, len(products), 2):
        first, second = products[m], products[m + 1]
        second[0] = first[0]
        second[1], second[2] = first[2], first[1]
        if FORM_USES_TWIST[form]:
            second[3] = first[3]
        if FORM_USES_AZIMUTH[form]:
            second[4], second[5] = first[5], first[4]


def free_tables(params) -> List[torch.Tensor]:
    """Every tensor the fit moves, once each: an exchange-symmetric product holds one of them twice."""
    tables = []
    for group in params:
        for table in group:
            if not any(table is seen for seen in tables):
                tables.append(table)
    return tables


def symmetrised_relative_entropy(reference_kt, model_kt, log_weight) -> torch.Tensor:
    """KL(p||q) + KL(q||p), the objective the tables are fitted on.

    KL(p||q) alone is mode-seeking: it measures the model only where the reference has weight, so nothing in it
    stops a product of tables from digging a deep well in a pose region the reference calls repulsive. Measured
    on TRP-ILE, the forward fit left a held-out relative entropy of 6.3 (F2) and 11.2 (F3) of the null model's,
    against 0.12 and 0.11 on the half it was fitted to: the fit had placed wells at poses it never saw. The
    reverse term is exactly the one that charges the model for weight the reference does not have, and it costs
    one more log-sum-exp over the same sample.
    """
    log_p = log_weight - reference_kt
    log_p = log_p - torch.logsumexp(log_p, 0)
    log_q = log_weight - model_kt
    log_q = log_q - torch.logsumexp(log_q, 0)
    return ((log_p.exp() - log_q.exp()) * (log_p - log_q)).sum()


def relative_entropy(reference_kt: torch.Tensor, model_kt: torch.Tensor,
                     log_weight: torch.Tensor) -> torch.Tensor:
    """KL(p||q) in nats between the two Boltzmann distributions over the pose sample, each pose carrying the
    log of its importance weight so that a sample drawn denser near contact still measures the uniform-pose
    relative entropy."""
    log_p = log_weight - reference_kt
    log_p = log_p - torch.logsumexp(log_p, 0)
    log_q = log_weight - model_kt
    log_q = log_q - torch.logsumexp(log_q, 0)
    return (log_p.exp() * (log_p - log_q)).sum()


def mean_square_error_kt(reference_kt, model_kt, log_weight) -> torch.Tensor:
    """The mean square error in kT over the uniform-pose measure, the objective the long-range tables are
    fitted on.

    Either relative entropy weights a pose by how much of one isolated pair's own Boltzmann distribution sits
    there, which for a long-range term is the wrong measure by the length of the tail: a pair at 11 A carries
    `exp(-0.2)` of the weight a pair at contact carries `exp(5.6)` of, so the objective is decided by the
    contact shell and reads the tail as noise. In a protein the opposite is true, because the number of side
    chain pairs at a separation grows as its shell does and almost every pair is in the tail. Fitted on the
    relative entropy, TRP-TRP's long table came out 1.0 kT too attractive from 9 to 12 A, which is where the
    pairs are, while matching the contact well it never carries. The error that matters to a term that is one
    of many is its error in energy at a pose, weighted by how often the system is there, and that is this.
    """
    return (torch.softmax(log_weight, 0) * (reference_kt - model_kt) ** 2).sum()


def mean_error_kt(reference_kt, model_kt, log_weight) -> float:
    """The signed mean error in kT over the uniform-pose measure, which for a long-range term is the part of
    the error that accumulates.

    A pose sample uniform in the ball already carries the `r^2` of the shell, so this mean is the error in the
    energy one residue reads from a uniform environment, divided by the number of neighbours in the table's
    range. An error that changes sign with distance cancels in it and costs a protein nothing; a bias does
    not, and 40 neighbours multiply it. Least squares on this measure drives it to zero where the relative
    entropy does not: on TRP-TRP it is -0.138 kT per neighbour fitted on the relative entropy and -0.017
    fitted on the mean square error, at the same RMS of 0.995 kT.
    """
    return float((torch.softmax(log_weight, 0) * (model_kt - reference_kt)).sum())


def boltzmann_rms_error_kt(reference_kt: torch.Tensor, model_kt: torch.Tensor,
                           log_weight: torch.Tensor) -> float:
    """The RMS of the form's error in kT over the reference Boltzmann distribution: the residual read where
    the pair actually spends its time, which the relative entropy alone does not give in energy units."""
    probability = torch.softmax(log_weight - reference_kt, 0)
    return float(torch.sqrt((probability * (reference_kt - model_kt) ** 2).sum()))


def fit_form(form, features, reference_kt, log_weight, train, radial, rng, objective, previous=None,
             max_iter=1000, smoothness=0.0, previous_form=None, exchange_symmetric=False):
    """`objective(reference_kt, model_kt, log_weight)` is what the fit minimises, and the two tables are
    fitted on different ones: `symmetrised_relative_entropy` short of the engine's cutoff, where the energy
    spans the repulsive core and only the pair's own Boltzmann measure keeps the fit finite, and
    `mean_square_error_kt` past it, where the energy is bounded and the measure that matters is how often a
    protein puts a pair there."""
    params = _initial_parameters(form, radial, rng, previous, previous_form, exchange_symmetric)
    optimizer = torch.optim.LBFGS(free_tables(params), max_iter=max_iter, tolerance_grad=1e-9,
                                  tolerance_change=1e-12, history_size=50,
                                  line_search_fn="strong_wolfe")

    def closure():
        optimizer.zero_grad()
        loss = objective(reference_kt[train], form_energy(form, params, features, train), log_weight[train])
        if smoothness:
            loss = loss + smoothness * table_roughness(form, params, radial)
        loss.backward()
        return loss

    optimizer.step(closure)
    return params


def fit_form_cross_validated(form, features, reference_kt, log_weight, train, radial, rng, objective,
                             previous, weights=SMOOTHNESS_WEIGHTS, max_iter=1000, previous_form=None,
                             exchange_symmetric=False):
    """The smoothness weight with the lowest two-fold cross-validated objective inside the fitted half, then
    the fit on all of it. The held-out half is never read."""
    folds = (train[: len(train) // 2], train[len(train) // 2:])
    score = {}
    for weight in weights:
        score[weight] = 0.0
        for fit_on, read_on in (folds, folds[::-1]):
            params = fit_form(form, features, reference_kt, log_weight, fit_on, radial, rng, objective,
                              previous, max_iter=max_iter // 2, smoothness=weight,
                              previous_form=previous_form, exchange_symmetric=exchange_symmetric)
            with torch.no_grad():
                score[weight] += float(objective(
                    reference_kt[read_on], form_energy(form, params, features, read_on), log_weight[read_on]))
    best = min(score, key=score.get)
    return fit_form(form, features, reference_kt, log_weight, train, radial, rng, objective, previous,
                    max_iter=max_iter, smoothness=best, previous_form=previous_form,
                    exchange_symmetric=exchange_symmetric), best


def sample_poses(model_a, model_b, count, cutoff_nm, pair_params, kbt_kj_mol, rng,
                 radial_nodes: int = 80, radial_orientations: int = 1500, inner_nm: float = 0.0,
                 uniform_fraction: float = 0.2, contact_nm: float = 0.0,
                 contact_fraction: float = 0.15):
    """Poses whose orientation is uniform on SO(3) and whose centre-to-centre distance comes from a mixture of
    three densities, with each pose carrying the log of its importance weight back to the uniform-pose measure
    the relative entropy is defined on.

    Drawing the distance uniformly over a cutoff that reaches 1.76 nm wastes the sample: for TRP-TRP only 3.9%
    of 50,000 poses are effective, too few to fit F4b's 768 coefficients. Drawing it from `r^2 exp(-W_iso/kT)`
    takes the whole radial concentration out of the weights and leaves the orientational part, which raises
    that to 13.6%. Drawn from that density alone, though, the sample stops dead at the repulsive wall: for
    LEU-ILE no pose of 20,000 falls below 4.1 A, and a table fitted on it put a 19 kT basin at 4.0 A, invisible
    to a held-out residual of 0.019 of null. Both directions of the objective are blind to a pose that is not
    in the sample. A fraction of the poses is therefore drawn uniformly in the ball, which reaches every
    distance, and the mixture density is used in the weight, so the estimator stays exact.

    Uniform in the ball reaches every distance but does not populate one: it is uniform in volume, so a 15 A
    ball sends 1.2% of that fraction inside 3.5 A. That left 73 poses of 30,000 below 3.5 A, enough to hold
    the isotropic radial table down but not to fix 30 angular coefficients at contact, and three Glu/Asp-Lys
    pairs came out of the full build with a false well of 11 to 20 kT at 2.8 to 3.3 A (`findings.md` 4.12).
    `contact_nm` adds a third component, uniform in `r` rather than in volume, over the range a short-range
    table has to be right on. Equal poses per shell is what the angular tables need, and the poses cost
    nothing in the forward objective because the reference is repulsive there and carries no Boltzmann
    weight; what they buy is the reverse term, which can only charge the model for weight the reference does
    not have at a pose that is in the sample.

    `inner_nm` restricts the poses to a shell, which is the measure a table that is zero inside that radius
    is fitted on: reaching further in would charge the objective for a repulsion the table cannot carry and
    has no gradient to answer with.

    The weight is normalised rather than left up to a constant, so that samples drawn for different rotamer
    state pairs of the same residue pair can be pooled into one fit.
    """
    from scipy.spatial.transform import Rotation

    radius = float(cutoff_nm)
    grid = np.linspace(max(inner_nm, 1e-3), radius, radial_nodes)
    radial_kt = radial_free_energy_kj_mol(model_a, model_b, grid, pair_params, kbt_kj_mol,
                                          radial_orientations, rng) / kbt_kj_mol
    tilted = grid ** 2 * np.exp(-(radial_kt - radial_kt.min()))
    cumulative = np.concatenate([[0.0], np.cumsum(0.5 * (tilted[1:] + tilted[:-1]) * np.diff(grid))])
    partition = float(cumulative[-1])
    cumulative /= partition
    tilted /= partition

    if contact_nm > radius:
        raise ValueError("a contact component to %.2f nm does not fit a ball of %.2f nm"
                         % (contact_nm, radius))
    contact = contact_fraction if contact_nm > inner_nm else 0.0
    tilted_fraction = 1.0 - uniform_fraction - contact
    if tilted_fraction <= 0.0:
        raise ValueError("the uniform and contact fractions leave nothing for the tilted component")

    shell = radius ** 3 - inner_nm ** 3
    component = rng.random(count)
    draw = rng.random(count)
    distance = np.where(
        component < tilted_fraction,
        np.interp(draw, cumulative, grid),
        np.where(component < tilted_fraction + uniform_fraction,
                 (inner_nm ** 3 + shell * draw) ** (1.0 / 3.0),
                 inner_nm + (contact_nm - inner_nm) * draw))
    uniform_density = 3.0 * distance ** 2 / shell
    mixture_density = (tilted_fraction * np.interp(distance, grid, tilted)
                       + uniform_fraction * uniform_density)
    if contact:
        mixture_density = mixture_density + contact * np.where(
            distance <= contact_nm, 1.0 / (contact_nm - inner_nm), 0.0)

    rotation = Rotation.random(count, random_state=rng).as_matrix()
    line = rng.standard_normal((count, 3))
    line /= np.linalg.norm(line, axis=1)[:, None]
    origin = (model_a["cg_bead_nm"] + distance[:, None] * line
              - np.einsum("nij,j->ni", rotation, model_b["cg_bead_nm"]))
    log_weight = np.log(uniform_density) - np.log(mixture_density)
    return rotation, origin, log_weight


def false_well_depth_kt(form: str, params, model_a, model_b, cutoff_nm: float, radial: RadialSpline,
                        pair_params, kbt_kj_mol: float, rng, count: int = 20000) -> Tuple[float, float]:
    """How far the fitted table's deepest basin lies below the deepest basin of the free energy it stands for,
    over poses drawn uniformly in the pair volume, with the distance at which the table bottoms out.

    This is the number the held-out relative entropy cannot report. That residual is Boltzmann-weighted by the
    reference, so it is near blind exactly where the reference is repulsive, which is where a table that digs a
    well puts one. A well there is not a small error: it is an attractive basin at a geometry the real pair
    cannot occupy, and the engine will drive structures into it. Comparing minima rather than pose-by-pose
    differences keeps the hard core out of the measure, where the reference reaches 1e10 kT and no finite table
    can follow it, nor needs to.
    """
    rotation, origin = random_poses(model_a, model_b, count, cutoff_nm, rng)
    reference = torch.tensor(
        pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt_kj_mol) / kbt_kj_mol)
    coordinates = pose_coordinates(model_a, model_b, rotation, origin)
    features = pose_features(coordinates, radial)
    with torch.no_grad():
        model = form_energy(form, params, features, torch.arange(count))
    bottom = int(torch.argmin(model))
    return float(reference.min() - model[bottom]), float(coordinates["distance_nm"][bottom]) / ANGSTROM_TO_NM


def table_roughness(form: str, params, radial: RadialSpline) -> torch.Tensor:
    """The sum of squared second differences of every table the engine would read, the azimuths periodic.
    F4b's bound stops a product from digging below its radial table but not from oscillating inside it, and
    with 768 coefficients on a 1.76 nm ball there are poses between the fitted ones."""
    bound = torch.tanh if FORM_BOUNDS_ANGULAR[form] else (lambda x: x)
    straight = lambda x: ((x[2:] - 2 * x[1:-1] + x[:-2]) ** 2).sum()
    periodic = lambda x: ((torch.roll(x, 1) - 2 * x + torch.roll(x, -1)) ** 2).sum()
    radial_of = radial.coefficients
    total = straight(radial_of(params[0][0]))
    for product in params[1:]:
        total = total + straight(radial_of(product[0])) + sum(straight(bound(x)) for x in product[1:4])
        total = total + sum(periodic(bound(x)) for x in product[4:])
    return total


def _drawn_sample(model_a, model_b, count, cutoff_nm, radial, pair_params, kbt_kj_mol, rng):
    rotation, origin, log_weight = sample_poses(model_a, model_b, count, cutoff_nm,
                                                pair_params, kbt_kj_mol, rng)
    reference = torch.tensor(
        pair_free_energy_kj_mol(model_a, model_b, rotation, origin, pair_params, kbt_kj_mol) / kbt_kj_mol)
    log_weight = torch.tensor(log_weight)
    effective = float(1.0 / (torch.softmax(log_weight - reference, 0) ** 2).sum())
    features = pose_features(pose_coordinates(model_a, model_b, rotation, origin), radial)
    return features, reference, log_weight, effective


def diagnose_pair(model_a, model_b, forms: Sequence[str], pair_params, kbt_kj_mol: float,
                  pose_count: int, rng, max_iter: int = 1000, sample_per_parameter: float = 8.0,
                  max_poses: int = 200000) -> Dict[str, object]:
    """Fit each form to the pair free energy and read the residual, the sample grown until it can carry the
    richest form asked for.

    A pair of one model against itself is a homotypic pair, so its two angular tables are shared, the same
    way `cg_pair_build.py` builds one (`_initial_parameters`).

    A fixed pose count does not serve every pair. The relative entropy is defined over the uniform-pose
    measure on a ball that reaches 18 A for TRP-TRP, while that pair's Boltzmann weight sits in a narrow set
    of contact orientations, so 20,000 poses leave an effective sample of 670 against F4b's 714 parameters.
    The sample is therefore drawn to a multiple of the parameter count, measured on a first batch, since the
    effective size grows linearly with the number of poses.
    """
    cutoff_nm = pair_cutoff_nm(model_a, model_b)
    radial = RadialSpline(grid_cutoff_ang(cutoff_nm / ANGSTROM_TO_NM))
    symmetric = model_a is model_b
    draw = lambda count: _drawn_sample(model_a, model_b, count, cutoff_nm, radial, pair_params,
                                       kbt_kj_mol, rng)
    features, reference, log_weight, effective = draw(pose_count)
    wanted = sample_per_parameter * max(free_parameter_count(form, radial, symmetric) for form in forms)
    if effective < wanted:
        pose_count = min(max_poses, int(pose_count * math.ceil(wanted / effective)))
        features, reference, log_weight, effective = draw(pose_count)

    order = torch.tensor(rng.permutation(pose_count))
    train, test = order[: pose_count // 2], order[pose_count // 2:]
    null_train = float(relative_entropy(reference[train], torch.zeros(len(train)), log_weight[train]))
    null_test = float(relative_entropy(reference[test], torch.zeros(len(test)), log_weight[test]))
    result = {
        "cutoff_ang": radial.cutoff_ang,
        "pose_count": pose_count,
        "effective_sample_size": effective,
        "null_relative_entropy": null_test,
        "held_out": {}, "fitted": {}, "rms_kt": {}, "coefficients": {}, "smoothness": {},
        "false_well_kt": {},
    }

    previous, previous_form = None, None
    for form in forms:
        if FORM_BOUNDS_ANGULAR[form]:
            params, weight = fit_form_cross_validated(form, features, reference, log_weight, train,
                                                      radial, rng, symmetrised_relative_entropy, previous,
                                                      max_iter=max_iter, previous_form=previous_form,
                                                      exchange_symmetric=symmetric)
            result["smoothness"][form] = weight
        else:
            params = fit_form(form, features, reference, log_weight, train, radial, rng,
                              symmetrised_relative_entropy, previous, max_iter=max_iter,
                              previous_form=previous_form, exchange_symmetric=symmetric)
        previous, previous_form = params, form
        with torch.no_grad():
            result["fitted"][form] = float(relative_entropy(
                reference[train], form_energy(form, params, features, train), log_weight[train])) / null_train
            model = form_energy(form, params, features, test)
            result["held_out"][form] = float(relative_entropy(
                reference[test], model, log_weight[test])) / null_test
            result["rms_kt"][form] = boltzmann_rms_error_kt(reference[test], model, log_weight[test])
        result["false_well_kt"][form] = false_well_depth_kt(form, params, model_a, model_b, cutoff_nm,
                                                            radial, pair_params, kbt_kj_mol, rng)
        result["coefficients"][form] = free_parameter_count(form, radial, symmetric)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="BU3: fit the pair forms to the CG-DM free energy.")
    parser.add_argument("--force-field", required=True, help="a directory under parameters/ (e.g. ff_3.0)")
    parser.add_argument("--upside-home", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--forms", default="F0,F2b,F3b,F4b")
    parser.add_argument("--pairs", default=",".join(f"{a}-{b}" for a, b in SCREEN_PAIRS))
    parser.add_argument("--poses", type=int, default=50000)
    parser.add_argument("--max-iter", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    root = args.upside_home.expanduser().resolve()
    ff_dir = root / "parameters" / args.force_field
    pair_params = dry_martini_pair_params(root / "example/16.MARTINI/dryMARTINI_itp/dry_martini_v2.1.itp")
    kbt_kj_mol = temperature_up(ff_dir, DRY_MARTINI_TEMPERATURE_K) * energy_conversion_kj_per_eup(ff_dir)
    models = state_models(ff_dir, root / "py/martinize.py")
    forms = args.forms.split(",")

    lines = ["%-9s %-5s %-7s %7s %6s %6s %6s | held-out, of null | RMS error, kT | false well, kT |"
             " fitted half | parameters: %s"
             % ("pair", "beads", "states", "poses", "ESS", "cutoff", "KL0", " ".join(forms))]
    print(lines[0], flush=True)
    for index, text in enumerate(args.pairs.split(",")):
        residue_a, residue_b = text.split("-")
        rng = np.random.default_rng([args.seed, index])
        model_a, model_b = most_probable_state(models, residue_a), most_probable_state(models, residue_b)
        result = diagnose_pair(model_a, model_b, forms, pair_params, kbt_kj_mol, args.poses, rng,
                               max_iter=args.max_iter)
        line = "%-9s %-5s %-7s %7d %6.0f %5.1fA %6.2f | %s | %s | %s | %s | %s" % (
            text, "%d,%d" % (len(model_a["bead_types"]), len(model_b["bead_types"])),
            "%d,%d" % (model_a["state"], model_b["state"]), result["pose_count"],
            result["effective_sample_size"], result["cutoff_ang"], result["null_relative_entropy"],
            " ".join("%6.3f" % result["held_out"][f] for f in forms),
            " ".join("%6.3f" % result["rms_kt"][f] for f in forms),
            " ".join("%6.2f@%.0fA" % result["false_well_kt"][f] for f in forms),
            " ".join("%6.3f" % result["fitted"][f] for f in forms),
            " ".join("%5d" % result["coefficients"][f] for f in forms))
        if result["smoothness"]:
            line += " | smoothness " + " ".join("%s %g" % (f, w) for f, w in result["smoothness"].items())
        lines.append(line)
        print(line, flush=True)
    if args.out:
        args.out.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
