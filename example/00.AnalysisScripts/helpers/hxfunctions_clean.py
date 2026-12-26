# a variety of functions and fittings
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit
from scipy.interpolate import interp1d

# pKD of D2O against temperature (K), the table 4.calc_D_uptake.py takes the base-catalysed rate's [OD-] from
pKD2O_at = interp1d([293, 298, 323, 348, 373], [15.05, 14.96, 14.18, 13.57, 13.11], kind='linear', fill_value='extrapolate')

# automatic RMSD cutoff (rmsd_cutoff_auto): smallest barrier, in kT, between the native basin and an unfolded one;
# the native basin is the lowest-RMSD minimum within RMSD_NATIVE_WINDOW kT of the deepest
RMSD_MIN_BARRIER = 1.0
RMSD_NATIVE_WINDOW = np.log(20)


def rmsd_cutoff_auto(rmsd, weights, min_barrier=RMSD_MIN_BARRIER, n_grid=400):
    """RMSD cutoff separating the native basin from a separate high-RMSD (unfolded) basin, or None if there is none.
    F = -ln p(ln RMSD) of the weighted frames: weighted histogram smoothed with Scott's bandwidth at the Kish N_eff.
    An unfolded basin is a higher-RMSD minimum behind a barrier at least min_barrier above the higher of the two
    minima (the largest such barrier). The cutoff is on the native side of that barrier, where F first reaches the
    unfolded basin's lowest F (at least min_barrier above the native minimum): unfolded frames that pass the cutoff
    open most residues and set the open fraction of the stable ones, which costs far more than a few native-tail
    frames left out. Returns (cutoff, profile)."""
    w = np.asarray(weights, dtype=float) / np.sum(weights)
    x = np.log(np.clip(np.asarray(rmsd, dtype=float), 0.1, None))
    edges = np.linspace(x.min(), x.max(), n_grid + 1)
    dx = edges[1] - edges[0]
    sd = np.sqrt(np.sum(w * (x - np.sum(w * x)) ** 2))
    bandwidth = max(sd * np.sum(w ** 2) ** 0.2, dx)  # at least one bin: weight on one frame has sd 0
    p = gaussian_filter1d(np.histogram(x, bins=edges, weights=w)[0] / dx, bandwidth / dx, mode='constant')
    F = -np.log(np.maximum(p, 1e-300))
    F -= F.min()
    profile = {'rmsd': np.exp(0.5 * (edges[1:] + edges[:-1])), 'F': F, 'note': 'one basin'}
    minima = [i for i in range(1, n_grid - 1) if F[i] <= F[i - 1] and F[i] < F[i + 1] and F[i] <= RMSD_NATIVE_WINDOW]
    if not minima:
        return None, profile
    native = minima[0]
    minima = [i for i in range(native + 1, n_grid - 1) if F[i] <= F[i - 1] and F[i] < F[i + 1]]
    best = None
    for j in minima:
        top = native + int(np.argmax(F[native:j + 1]))
        height = F[top] - max(F[native], F[j])
        if height >= min_barrier and (best is None or height > best[1]):
            best = (top, height, j)
    if best is None:
        profile['note'] = 'native basin at %.1f A, no barrier >= %.1f kT to a higher-RMSD basin' % (
            profile['rmsd'][native], min_barrier)
        return None, profile
    top, height, j = best
    level = max(F[top:].min(), F[native] + min_barrier)
    cut = native + int(np.argmax(F[native:top + 1] >= level))
    profile['note'] = 'native basin at %.1f A, unfolded basin at %.1f A, barrier %.1f kT at %.1f A' % (
        profile['rmsd'][native], profile['rmsd'][j], height, profile['rmsd'][top])
    return float(profile['rmsd'][cut]), profile


def numerical_derivative(x, y):
    dydx = np.gradient(y, x)
    return dydx


def myexp(x, tau):
    return 1 - np.exp(-(x / tau))


def mystretchsig(x, sig, b):
    return 1 - np.exp(-np.exp(b * (x - sig) * np.log(10)))


def fitstretchsig(ys, xs, fout=False, bmax=1.0):
    if np.sum(np.isnan(ys)):
        return [-10, -10]
    xs1 = np.log10(xs)
    mydy = numerical_derivative(xs1, ys)
    sig1 = xs1[np.argmax(mydy)]
    ptab = curve_fit(
        mystretchsig,
        xs1,
        ys,
        method='trf',
        p0=[sig1, 0.5],
        bounds=([-9, 0.0], [9.0, bmax]),
        full_output=fout,
    )
    return ptab


def peptide_kchem(kchem, start, end):
    """kchem of the exchanging sites of peptide start..end (1-based, inclusive):
    the first two residues back-exchange and prolines have no amide H (kchem = 0)."""
    k = np.asarray(kchem[start + 1:end], dtype=float)
    return k[k > 0]


def methods_time_grid(kfast, kslow, dx=0.2):
    """Log-uniform times from one decade before the fastest to one decade after the slowest rate."""
    x1 = np.floor(-np.log10(kfast)) - 1
    x2 = np.ceil(-np.log10(kslow)) + 1
    return 10.0 ** np.arange(x1, x2 + 0.5 * dx, dx)


def fit_rates(ks, ts):
    """Stretched-exponential fit (sig = -log10 k_str, beta) to the mean uptake of sites with rates ks."""
    ys = np.mean(1 - np.exp(-np.outer(ks, ts)), axis=0)
    popt, pcov = fitstretchsig(ys, ts)
    return popt, np.sqrt(np.diag(pcov))


# Peptide procedure of the lab's HX-MS analysis (Baxa notebook): fit peptides with more than MIN_POINTS
# measurements; keep those whose max-D reference, normalized uptake change and dG_eff reach the minimums
# and whose final normalized uptake is at most MAX_D_FINAL_NORM. D values in %.
MIN_POINTS = 4
MIN_D_MAX = 40.0
MIN_DELTA_D_NORM = 40.0
MAX_D_FINAL_NORM = 110.0
MIN_DG_EFF = 0.3
PEPTIDE_FIELDS = ['n_hx', 'n_points', 'D_max', 'D_fwd', 'delta_D_norm', 'D_final_norm', 'log10_kchem_gmean',
                  'log10_kstr', 'log10_kstr_err', 'beta_exp', 'beta_exp_err', 'log10_kchem_str',
                  'log10_kchem_str_err', 'beta_chem', 'beta_chem_err', 'beta_rel', 'beta_rel_err', 'dG_eff',
                  'dG_eff_err']


def max_d_reference(df, all_d_state, t_min, t_cut):
    """Max-D reference (%D) per (Start, End): the larger of the last %D at t_min < t < t_cut, maximized over
    all protein states, and the all-D control (all_d_state at t > t_cut)."""
    t = df['Deut Time (sec)']
    window = df[(t > t_min) & (t < t_cut)].dropna(subset=['%D'])
    last = window.loc[window.groupby(['Protein State', 'Start', 'End'])['Deut Time (sec)'].idxmax()]
    all_d = df[(df['Protein State'] == all_d_state) & (t > t_cut)]
    return pd.concat([last, all_d]).groupby(['Start', 'End'])['%D'].max()


def forward_d(df, all_d_state, t_min):
    """Forward-exchange level (%D) per (Start, End): all_d_state at 0 < t <= t_min (empty when t_min = 0)."""
    t = df['Deut Time (sec)']
    return df[(df['Protein State'] == all_d_state) & (t > 0) & (t <= t_min)].groupby(['Start', 'End'])['%D'].max()


def chem_time_grid(kp, t_first, t_last, dx=0.2):
    """beta_chem time grid: log-uniform from a decade below min(1/k_max, t_first) to a decade above
    max(1/k_min, t_last), end point excluded."""
    lo = int(np.floor(np.log10(min(1 / kp.max(), t_first)))) - 1
    hi = int(np.ceil(np.log10(max(1 / kp.min(), t_last)))) + 1
    return 10.0 ** np.arange(lo, hi, dx)


def fit_peptide(t, d, d_max, d_fwd, kp, T, t_min, t_cut):
    """Fit one peptide in one state. t, d: all its measured times (s) and %D; d_max, d_fwd: max-D reference
    and forward-exchange level (%D); kp: kchem of its exchanging sites; T in K. Fits
    D_norm = (d - d_fwd) / (d_max - d_fwd) at t_min < t < t_cut. Returns the record (PEPTIDE_FIELDS plus
    fitted, kept) and all points (time_s, D, D_norm in %, fit = inside the fit window)."""
    order = np.argsort(t, kind='stable')
    t, d = t[order], d[order]
    window = (t > t_min) & (t < t_cut)
    with np.errstate(divide='ignore', invalid='ignore'):
        d_norm = (d - d_fwd) / (d_max - d_fwd)
    points = pd.DataFrame({'time_s': t, 'D': d, 'D_norm': 100 * d_norm, 'fit': window})
    t_fit, y = t[window], d_norm[window]
    rec = dict(fitted=False, kept=False, **dict.fromkeys(PEPTIDE_FIELDS, np.nan))
    rec.update(n_hx=kp.size, n_points=t_fit.size, D_max=d_max, D_fwd=d_fwd)
    if kp.size:
        rec['log10_kchem_gmean'] = np.mean(np.log10(kp))
    if t.size <= MIN_POINTS or t_fit.size < 2 or kp.size == 0 or not np.isfinite(d_max) or d_max == d_fwd:
        return rec, points
    rec.update(delta_D_norm=100 * (y[-1] - y[0]), D_final_norm=100 * y[-1])
    try:
        (s, b), pcov = fitstretchsig(y, t_fit)
    except RuntimeError as exc:
        print('stretched-exp fit failed: %s' % exc)
        return rec, points
    se, be = np.sqrt(np.diag(pcov))
    (sc, bc), (sec, bec) = fit_rates(kp, chem_time_grid(kp, t_fit[0], t_fit[-1]))
    dg, dg_err = dgeff(sc, bc, s, b, T, sec, bec, se, be)
    rec.update(
        fitted=True, log10_kstr=-s, log10_kstr_err=se, beta_exp=b, beta_exp_err=be, log10_kchem_str=-sc,
        log10_kchem_str_err=sec, beta_chem=bc, beta_chem_err=bec, beta_rel=b / bc,
        beta_rel_err=b / bc * np.hypot(be / b, bec / bc), dG_eff=dg, dG_eff_err=dg_err,
    )
    rec['kept'] = bool(d_max / 100 >= MIN_D_MAX / 100 and y[-1] - y[0] >= MIN_DELTA_D_NORM / 100
                       and y[-1] <= MAX_D_FINAL_NORM / 100 and dg >= MIN_DG_EFF)
    return rec, points


def dgeff(s_chem, b_chem, s_obs, b_obs, T, se_chem=0.0, be_chem=0.0, se_obs=0.0, be_obs=0.0):
    """Effective dG (kcal/mol) and its error from stretched-exp fits of the unstructured and observed uptake."""
    pf = pfave(s_chem, b_chem, s_obs, b_obs)
    rel = relerrpfave(s_chem, b_chem, s_obs, b_obs, se_chem, be_chem, se_obs, be_obs)
    return dgcalc(pf, T), 0.001987 * T * rel


def residue_mean(starts, ends, values, length, weights=None):
    """Weighted mean of peptide values over the exchanging range (start+2..end) covering each residue.
    Index r-1 holds residue r; NaN where no peptide with a finite value covers it."""
    weights = np.ones(len(values)) if weights is None else weights
    total = np.zeros(length)
    norm = np.zeros(length)
    count = np.zeros(length, dtype=int)
    for start, end, value, weight in zip(starts, ends, values, weights):
        if np.isfinite(value):
            total[start + 1:end] += weight * value
            norm[start + 1:end] += weight
            count[start + 1:end] += 1
    with np.errstate(invalid='ignore', divide='ignore'):
        return total / norm, count


def pfave(s1, b1, s2, b2):
    sf = 1.7810724179874677
    return 10 ** (s2 - s1) * sf ** (1 / b1 - 1 / b2)


def relerrpfave(s1, b1, s2, b2, se1, be1, se2, be2):
    sf = 1.7810724179874677
    relb1 = be1 / (b1 ** 2)
    relb2 = be2 / (b2 ** 2)
    return np.sqrt((np.log(10)) ** 2 * (se1 ** 2 + se2 ** 2) + (np.log(sf)) ** 2 * (relb1 ** 2 + relb2 ** 2))


def dgcalc(pf, T):
    return 0.001987 * T * np.log(pf)


def dgerr(pf, pferr, T):
    return abs(0.001987 * T * pferr / pf)


def getkchem(sequence, pD, T):
    myT = T
    pD_corr = pD
    mol_type = "poly"

    aa = ["A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y"]

    Ea_a = 14
    Ea_b = 17
    Ea_w = 19

    Ea_asp = 1
    Ea_glu = 1.083
    Ea_his = 7.5

    Kw = float(pKD2O_at(myT))

    D_plus = np.power(10, -pD_corr)
    OD_minus = np.power(10, pD_corr - Kw)

    ka_poly = (np.power(10, 1.62)) / 60
    kb_poly = (np.power(10, 10.18)) / 60
    kw_poly = (np.power(10, -1.5)) / 60

    ka_oligo = ka_poly * 2.34
    kb_oligo = kb_poly * 1.35
    kw_oligo = kw_poly * 1.585
    if mol_type == "poly":
        ka = ka_poly
        kb = kb_poly
        kw = kw_poly
    elif mol_type == "oligo":
        ka = ka_oligo
        kb = kb_oligo
        kw = kw_oligo
    else:
        ka = kb = kw = -1

    dT_R = ((1 / myT) - (1 / 293)) / 0.001987
    Ft_a = np.exp(-Ea_a * dT_R)
    Ft_b = np.exp(-Ea_b * dT_R)
    Ft_w = np.exp(-Ea_w * dT_R)
    pKc_asp = -1 * np.log10(np.power(10, -4.48) * np.exp(-Ea_asp * (((1 / myT) - (1 / 278)) / 0.001987)))
    pKc_glu = -1 * np.log10(np.power(10, -4.93) * np.exp(-Ea_glu * (((1 / myT) - (1 / 278)) / 0.001987)))
    pKc_his = -1 * np.log10(np.power(10, -7.42) * np.exp(-Ea_his * (((1 / myT) - (1 / 278)) / 0.001987)))
    lambda_ma = [0, -0.54, np.log10(np.power(10, -0.90 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, 0.90 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, -0.60 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, -0.90 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), -0.52, -0.22, np.log10(np.power(10, -0.80 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, -pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.91, -0.56, -0.57, -0.64, -0.58, 0, -0.47, -0.59, -0.437992278, -0.79, -0.739022273, -0.4, -0.41]
    rho_ma = [0, -0.46, np.log10(np.power(10, -0.12 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, 0.58 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, -0.27 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, 0.31 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), -0.43, 0.218176047, np.log10(np.power(10, -0.51 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, -pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.59, -0.29, -0.13, -0.28, -0.13, -0.194773472, -0.27, -0.32, -0.388518935, -0.468073126, -0.3, -0.44, -0.37]
    lambda_mb = [0, 0.62, np.log10(np.power(10, 0.69 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, 0.10 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, 0.24 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, -0.11 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), -0.235859464, -0.03, np.log10(np.power(10, 0.80 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, -0.10 - pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.73, -0.04, -0.576252728, -0.008954843, 0.49, 0, 0.06, 0.076712254, 0.37, -0.06625798, -0.701934483, -0.41, -0.27]
    rho_mb = [0, 0.55, np.log10(np.power(10, 0.60 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, -0.18 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, 0.39 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, -0.15 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), 0.063131587, 0.17, np.log10(np.power(10, 0.83 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, 0.14 - pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.23, 0.12, -0.21, 0.11, 0.32, -0.24, 0.2, 0.22, 0.299550286, 0.2, -0.14, -0.11, 0.05]

    p = {"aa": aa, "lambda_ma": lambda_ma, "rho_ma": rho_ma, "lambda_mb": lambda_mb, "rho_mb": rho_mb}
    p_df = pd.DataFrame(p)

    Fa_a = []
    Fb_b = []
    Fb_w = []
    for i, s in enumerate(sequence):
        if s == 'P':
            Fa = 0
            Fb = 0
        else:
            if i == 0:
                Fa = 0
                Fb = 0
            elif i == 1:
                Fa = np.power(10, p_df.loc[p_df['aa'] == sequence[i], 'lambda_ma'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_ma'].iloc[0] - 1.32)
                Fb = np.power(10, p_df.loc[p_df['aa'] == sequence[i], 'lambda_mb'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_mb'].iloc[0] + 1.62)
            elif i == len(sequence) - 1:
                Fa = np.power(10, p_df.loc[p_df['aa'] == sequence[i], 'lambda_ma'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_ma'].iloc[0] + 0.95)
                Fb = np.power(10, p_df.loc[p_df['aa'] == sequence[i], 'lambda_mb'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_mb'].iloc[0] - 1.80)
            else:
                Fa = np.power(10, p_df.loc[p_df['aa'] == sequence[i], 'lambda_ma'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_ma'].iloc[0])
                Fb = np.power(10, p_df.loc[p_df['aa'] == sequence[i], 'lambda_mb'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_mb'].iloc[0])
        Fa_as = Fa * D_plus * ka * Ft_a
        Fa_a.append(Fa_as)

        Fb_bs = Fb * OD_minus * kb * Ft_b
        Fb_b.append(Fb_bs)

        Fb_ws = Fb * kw * Ft_w
        Fb_w.append(Fb_ws)

    Fa_a = np.array(Fa_a)
    Fb_b = np.array(Fb_b)
    Fb_w = np.array(Fb_w)

    k_chem = Fa_a + Fb_b + Fb_w
    return k_chem
