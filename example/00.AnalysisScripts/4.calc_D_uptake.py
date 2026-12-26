#!/usr/bin/env python

import csv, glob, os, sys, runpy

import numpy as np
import scipy as sp
import pandas as pd
import matplotlib
if 'MPLBACKEND' not in os.environ:
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.backends.backend_pdf as pdf
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import LogLocator
from helpers.advanced_analysis_utils import load_pdb_numbering
from helpers.function import select_state_file
from scipy.interpolate import interp1d
from scipy.optimize import minimize_scalar

import pymbar
import scienceplots  # noqa: F401, registers the 'science' styles

from helpers import hxfunctions_clean as hxf

sans_serif_fonts = ['Arial', 'DejaVu Sans', 'Liberation Sans', 'Helvetica']

analysis_mode = os.environ.get('analysis_mode', 'uptake').strip().lower()

if analysis_mode in ('stability', 'stability_hxms'):
    os.environ.setdefault('pdb_id', 'glpG-RKRK-79HIS')
    os.environ.setdefault('sim_id', 'memb_test')
    os.environ.setdefault('n_rep', '48')
    os.environ.setdefault('start_frame', '100')
    os.environ.setdefault('T_targets', '0.80,0.85,0.90')
    os.environ.setdefault('target_T', '0.8')
    os.environ.setdefault('m_sens', '0.04')
    os.environ.setdefault('reference_temperature', '0.85')
    runpy.run_module('helpers.calc_hdx_ht', run_name='__main__')
    raise SystemExit(0)
if analysis_mode != 'uptake':
    raise SystemExit('unsupported analysis_mode: %s' % analysis_mode)


def bool_env(name, default):
    raw = os.environ.get(name)
    if raw is None:
        return default
    return raw.strip().lower() in ('1', 'true', 'yes', 'y', 'on')


pdb_id = os.environ.get('pdb_id', 'glpG-RKRK-79HIS')  # checkme
sim_id = os.environ.get('sim_id', 'memb_test')  # checkme
start_frame = int(os.environ.get('start_frame', '100'))  # checkme
# frames above this CA RMSD (A) are left out, since Upside can unfold a protein that then never refolds:
# 'auto' (barrier in the RMSD free-energy profile, hxfunctions_clean.rmsd_cutoff_auto), a number, or 'none'
rmsd_cutoff = os.environ.get('rmsd_cutoff', 'auto').strip().lower()  # checkme

HXMS_method = os.environ.get('HXMS_method', 'D_norm_uptake')  # checkme
protein_state = os.environ.get('protein_state', 'pd9')  # checkme
exp_data_file = os.environ.get('exp_data_file', 'GlpG psWT Sub final peptides up sum 11192024.csv')  # checkme
skip_experiment_data = bool_env('skip_experiment_data', False)

work_dir = './'
n_rep = int(os.environ.get('n_rep', '48'))  # checkme

input_dir = '{}/inputs'.format(work_dir)
output_dir = '{}/outputs'.format(work_dir)
result_dir = '{}/results'.format(work_dir)
run_dir = '{}/{}'.format(output_dir, sim_id)
fig_dir = 'results'
pdb_dir = '{}/pdb'.format(work_dir)

os.makedirs(fig_dir, exist_ok=True)
os.makedirs(result_dir, exist_ok=True)

# set kchem params

mol_type = os.environ.get('mol_type', 'poly').strip().lower()  # checkme

aa = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']

Ea_a = 14
Ea_b = 17
Ea_w = 19

Ea_asp = 1
Ea_glu = 1.083
Ea_his = 7.5

single_T = bool_env('single_T', True)  # checkme
legacy_temperature_setting = os.environ.get('legacy_T_range')
if legacy_temperature_setting:
    legacy_T_range = np.asarray(
        [float(value.strip()) for value in legacy_temperature_setting.split(',') if value.strip()],
        dtype=float,
    )
    if legacy_T_range.size == 0:
        raise ValueError('legacy_T_range must contain at least one Upside temperature')
else:
    legacy_T_range = np.array([1.14], dtype=float)
# legacy_T_range = np.array([0.84, 0.85, 0.92, 0.99, 1.1], dtype=float)

T_search_range = (0.7, 1.2)
# peptides starting at or before this PDB residue number are left out of the temperature fit (checkme: a
# disordered expression tag); 0 fits every peptide
T_fit_exclude_through = int(os.environ.get('T_fit_exclude_through', '0'))

sim_T_data = np.array([0.7, 0.71, 0.73, 0.74, 0.76, 0.77, 0.79, 0.8, 0.82, 0.84, 0.85, 0.87, 0.89, 0.9, 0.92, 0.94, 0.96, 0.98, 1, 1.02, 1.04, 1.06, 1.08, 1.2])
real_K_data = np.array([245.411765, 248.917647, 255.929412, 259.435294, 266.447059, 269.952941, 276.964706, 280.470588, 287.482353, 294.494118, 298, 305.011765, 312.023529, 315.529412, 322.541176, 329.552941, 336.564706, 343.576471, 350.588235, 357.6, 364.611765, 371.623529, 378.635294, 420.705882])
sim_T_to_real_K = interp1d(sim_T_data, real_K_data, kind='linear', fill_value='extrapolate')

pKD2O_temps = np.array([293, 298, 323, 348, 373], dtype=float)
pKD2O_values = np.array([15.05, 14.96, 14.18, 13.57, 13.11], dtype=float)
real_K_to_pKD2O = interp1d(pKD2O_temps, pKD2O_values, kind='linear', fill_value='extrapolate')

T_ref_K = 293.0
T_acid_K = 278.0

# for calculation of protein HX in D2O
pD_corr = float(os.environ.get('pD_corr', '6.70'))  # checkme pD_read+0.4
D_plus = np.power(10, -pD_corr)

ka_poly = (np.power(10, 1.62)) / 60
kb_poly = (np.power(10, 10.18)) / 60
kw_poly = (np.power(10, -1.5)) / 60

ka_oligo = ka_poly * 2.34
kb_oligo = kb_poly * 1.35
kw_oligo = kw_poly * 1.585

if mol_type == 'poly':
    ka = ka_poly
    kb = kb_poly
    kw = kw_poly
elif mol_type == 'oligo':
    ka = ka_oligo
    kb = kb_oligo
    kw = kw_oligo
else:
    sys.exit()

# load data

Pot = []
Rg = []
Rmsd = []
Hb = []
Ts = []
T = []
PS = []
for i in range(n_rep):
    Pot.append(np.load('{}/{}_{}_{}_Energy.npy'.format(result_dir, pdb_id, sim_id, i))[:, 0])
    Rg.append(np.load('{}/{}_{}_{}_Rg.npy'.format(result_dir, pdb_id, sim_id, i)))
    Hb.append(np.load('{}/{}_{}_{}_Hbond.npy'.format(result_dir, pdb_id, sim_id, i)))
    Rmsd.append(np.load('{}/{}_{}_{}_Rmsd.npy'.format(result_dir, pdb_id, sim_id, i)))
    PS.append(np.load('{}/{}_{}_{}_PS.npy'.format(result_dir, pdb_id, sim_id, i)))

    t = np.load('{}/{}_{}_{}_T.npy'.format(result_dir, pdb_id, sim_id, i))
    nsize = Pot[-1].size
    Ts.append(np.zeros(nsize) + t)
    T.append(t)

min_idx = np.min([len(Rmsd[i]) for i in range(n_rep)])

Rmsd_idx = [Rmsd[i][:min_idx] for i in range(n_rep)]
Pot_idx = [Pot[i][:min_idx] for i in range(n_rep)]
Rg_idx = [Rg[i][:min_idx] for i in range(n_rep)]
Hb_idx = [Hb[i][:min_idx] for i in range(n_rep)]
Ts_idx = [Ts[i][:min_idx] for i in range(n_rep)]
PS_idx = [PS[i][:min_idx] for i in range(n_rep)]

Rmsd = np.array(Rmsd_idx)
Pot = np.array(Pot_idx)
Rg = np.array(Rg_idx)
Hb = np.array(Hb_idx)
Ts = np.array(Ts_idx)
T = np.array(T)
PS = np.array(PS_idx)

# analysis temperature: analysis_T if set; else legacy_T_range if set in the environment; else, for a
# constant-temperature run, the run's temperature (reweighting it to another T leaves N_eff ~ 1); else 1.14
analysis_T = os.environ.get('analysis_T', '').strip()  # checkme
run_T = np.unique(np.round(T.astype(float), 6))
if analysis_T:
    legacy_T_range = np.array([float(analysis_T)])
    print('analysing at analysis_T = %.3f (replica T %.3f to %.3f)' % (legacy_T_range[0], run_T.min(), run_T.max()))
elif run_T.size == 1 and not legacy_temperature_setting:
    legacy_T_range = run_T
    print('all replicas at T = %.3f: analysing at that temperature' % run_T[0])

res = np.loadtxt('{}/{}.resid'.format(result_dir, pdb_id), dtype=int)
n_res = res.size
res_to_idx = {int(residue): idx for idx, residue in enumerate(res)}

# PDB_to_initial_structure.py marks a cis-proline with '*', which is not a residue
fasta = np.char.replace(np.loadtxt('{}/{}.fasta'.format(input_dir, pdb_id), skiprows=1, dtype=str), '*', '')

if np.size(fasta) == 1:
    sequence = fasta.tolist()
    seq = fasta.reshape(1)[0]
else:
    sequence = ''.join(fasta)
    seq = np.array(sequence).reshape(1)[0]

# Peptide Start/End are PDB residue numbers; this is the Upside residue index of each.
pdb_chain, pdb_resnum = load_pdb_numbering(input_dir, pdb_id)
pdb_position = {int(number): index for index, number in enumerate(pdb_resnum)}


def chain_first_residues(chain_breaks_path, n_residue):
    """First residue of every chain. A break PDB_to_initial_structure.py records inside one chain (missing
    residues; its second line counts the segments of each chain) is not a terminus."""
    if not os.path.exists(chain_breaks_path):
        return [0]
    with open(chain_breaks_path) as handle:
        lines = handle.read().splitlines()
    segment_first = [0] + [int(x) for x in lines[0].split()]
    segments_per_chain = [int(x) for x in lines[1].split()]
    if sum(segments_per_chain) != len(segment_first) or segment_first[-1] >= n_residue:
        raise SystemExit('{} does not describe a {}-residue sequence'.format(chain_breaks_path, n_residue))
    return [segment_first[k] for k in np.cumsum([0] + segments_per_chain[:-1])]


# Every chain has its own termini: its first residue has no amide H, its second carries the N-terminal (NH3+)
# correction and its last the C-terminal (COO-) correction (Bai et al. 1993).
chain_start = set(chain_first_residues('{}/{}.chain_breaks'.format(input_dir, pdb_id), len(sequence)))
chain_end = set(i - 1 for i in chain_start if i > 0) | {len(sequence) - 1}


def build_time_grid_from_log_times(log_times):
    log_times = np.asarray(log_times, dtype=float)
    if log_times.ndim > 1:
        log_times = log_times[0]

    log_times = log_times[~np.isnan(log_times)]
    log_times = np.unique(log_times)
    log_times.sort()

    if log_times.size == 0:
        return np.array([])
    if log_times.size == 1:
        return np.power(10, log_times)

    step = float(np.mean(np.diff(log_times)))
    return np.asarray([10 ** s for s in np.arange(np.min(log_times), np.max(log_times) + step, step)])


def build_default_time_grid(log_start=-1.0, log_stop=5.0, log_step=0.02):
    return np.asarray([10 ** s for s in np.arange(log_start, log_stop, log_step)])


def sanitize_peptides(peptide_starts, peptide_ends, peptide_labels, sequence_str, source_name):
    """Peptides by PDB residue number. A peptide with residues the structure lacks is skipped; one whose sequence
    differs from the structure's at its numbers means the two numberings disagree, and stops the analysis."""
    starts = np.asarray(peptide_starts)
    ends = np.asarray(peptide_ends)
    labels = np.asarray(peptide_labels, dtype=str)
    if len(pdb_position) != pdb_resnum.size:
        raise SystemExit('{} repeats PDB residue numbers across chains; peptide Start/End cannot name a residue'.format(pdb_id))

    valid_starts = []
    valid_ends = []
    valid_labels = []

    for start, end, label in zip(starts, ends, labels):
        try:
            start = int(start)
            end = int(end)
        except (TypeError, ValueError):
            print('skip peptide (bad bounds): %s %s' % (start, end))
            continue

        if end < start or any(number not in pdb_position for number in range(start, end + 1)):
            print('skip peptide (residues not in the structure): %s %s-%s' % (source_name, start, end))
            continue

        expected_label = sequence_str[pdb_position[start]:pdb_position[end] + 1]
        label = label.strip()
        if label and label != expected_label:
            raise SystemExit('%s peptide %s-%s reads %s, the structure has %s at those PDB residue numbers'
                             % (source_name, start, end, label, expected_label))

        valid_starts.append(start)
        valid_ends.append(end)
        valid_labels.append(label if label else expected_label)

    return (
        np.asarray(valid_starts, dtype=int),
        np.asarray(valid_ends, dtype=int),
        np.asarray(valid_labels, dtype=str),
    )


def load_legacy_inputs():
    if skip_experiment_data:
        print('skip_experiment_data enabled, skipping HXMS ref load')
        return np.array([]), np.array([]), np.array([]), np.array([])

    base = '%s/%s' % (output_dir, sim_id)
    time_pattern = '%s_%s_time_peps_*.npy' % (pdb_id, HXMS_method)
    time_matches = glob.glob('%s/%s' % (base, time_pattern))
    if not time_matches:
        print('legacy time grid not found, skipping')
        return np.array([]), np.array([]), np.array([]), np.array([])

    try:
        legacy_time_log = np.load(select_state_file(time_matches, protein_state, 'legacy time grid'))
    except Exception as exc:
        print('failed to load legacy time grid: %s' % exc)
        return np.array([]), np.array([]), np.array([]), np.array([])

    try:
        with open('{}/{}/{}_pep_ids.csv'.format(output_dir, sim_id, pdb_id), 'r', encoding='utf-8-sig') as f:
            rows = list(csv.reader(f))
    except FileNotFoundError:
        print('legacy peptide ID file not found, skipping')
        return np.array([]), np.array([]), np.array([]), np.array([])

    if len(rows) < 3:
        print('legacy peptide ID file incomplete, skipping')
        return np.array([]), np.array([]), np.array([]), np.array([])

    legacy_times = build_time_grid_from_log_times(legacy_time_log)
    legacy_starts, legacy_ends, legacy_labels = sanitize_peptides(rows[0], rows[1], rows[2], seq, 'legacy')
    return legacy_times, legacy_starts, legacy_ends, legacy_labels


def load_optional_array(path, description):
    try:
        return np.load(path)
    except FileNotFoundError:
        print('%s not found: %s' % (description, path))
    except Exception as exc:
        print('failed to load %s (%s): %s' % (description, path, exc))
    return None


def load_legacy_reference_curves():
    if skip_experiment_data:
        return None

    base = '%s/%s' % (output_dir, sim_id)
    peps = None
    d_norm_peps = None

    for suffix, desc in [('_peps_*.npy', 'legacy peptide list'), ('_d_norm_peps_*.npy', 'legacy peptide uptake curves')]:
        matches = glob.glob('%s/%s_%s%s' % (base, pdb_id, HXMS_method, suffix))
        if not matches:
            matches = glob.glob('%s/%s_%s%s%s.npy' % (base, pdb_id, HXMS_method, suffix.replace('*', ''), protein_state))
        if not matches:
            print('%s not found in %s' % (desc, base))
            return None
        arr = np.load(select_state_file(matches, protein_state, desc))
        if suffix == '_peps_*.npy':
            peps = arr
        else:
            d_norm_peps = arr

    if peps is None or d_norm_peps is None:
        return None

    return {
        'peps': np.asarray(peps, dtype=str).reshape(-1),
        'd_norm_peps': np.asarray(d_norm_peps, dtype=float),
    }


def load_experimental_data():
    if skip_experiment_data:
        print('skip_experiment_data enabled, skipping exp data load')
        return pd.DataFrame()

    exp_csv_path = '%s/%s' % (pdb_dir, exp_data_file)
    try:
        exp_df = pd.read_csv(exp_csv_path, encoding='utf-8-sig')
    except FileNotFoundError:
        print('exp data file not found: %s' % exp_csv_path)
        return pd.DataFrame()
    except Exception as exc:
        print('failed to load exp data: %s' % exc)
        return pd.DataFrame()

    exp_df.columns = exp_df.columns.str.strip()
    exp_df['Protein State'] = exp_df['Protein State'].astype(str).str.strip()
    exp_df = exp_df[exp_df['Protein State'].str.contains(protein_state, na=False)].copy()
    exp_df['Deut Time (sec)'] = pd.to_numeric(exp_df['Deut Time (sec)'], errors='coerce')
    exp_df['%D'] = pd.to_numeric(exp_df['%D'], errors='coerce')
    exp_df['Start'] = pd.to_numeric(exp_df['Start'], errors='coerce')
    exp_df['End'] = pd.to_numeric(exp_df['End'], errors='coerce')
    exp_df = exp_df.dropna(subset=['Deut Time (sec)', '%D', 'Start', 'End'])

    if exp_df.empty:
        print("no rows matched protein state '%s'" % protein_state)
        return pd.DataFrame()

    print('loaded exp data: %s' % exp_csv_path)
    print('%d unique peptides for %s' % (len(exp_df[['Start', 'End']].drop_duplicates()), protein_state))
    return exp_df


def build_experimental_peptides(exp_df):
    if exp_df.empty:
        return np.array([]), np.array([]), np.array([])

    exp_peptides = exp_df[['Start', 'End', 'Sequence']].drop_duplicates().astype({'Start': int, 'End': int})
    return sanitize_peptides(
        exp_peptides['Start'].values,
        exp_peptides['End'].values,
        exp_peptides['Sequence'].values,
        seq,
        'experimental',
    )


def export_peptide_ids(output_path, peptide_starts, peptide_ends, peptide_labels):
    with open(output_path, 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(peptide_starts)
        writer.writerow(peptide_ends)
        writer.writerow(peptide_labels)


def calculate_temperature_parameters(T_target, mode):
    if mode == 'legacy':
        real_K = float((T_target / 0.85) * 298.0)
    elif mode == 'exp':
        real_K = float(sim_T_to_real_K(T_target))
    else:
        raise ValueError('Unknown temperature mode: {}'.format(mode))
    OD_minus = np.power(10, pD_corr - float(real_K_to_pKD2O(real_K)))

    dT_R = ((1 / real_K) - (1 / T_ref_K)) / 0.001987

    Ft_a = np.exp(-Ea_a * dT_R)
    Ft_b = np.exp(-Ea_b * dT_R)
    Ft_w = np.exp(-Ea_w * dT_R)

    pKc_asp = -1 * np.log10(np.power(10, -4.48) * np.exp(-Ea_asp * (((1 / real_K) - (1 / T_acid_K)) / 0.001987)))
    pKc_glu = -1 * np.log10(np.power(10, -4.93) * np.exp(-Ea_glu * (((1 / real_K) - (1 / T_acid_K)) / 0.001987)))
    pKc_his = -1 * np.log10(np.power(10, -7.42) * np.exp(-Ea_his * (((1 / real_K) - (1 / T_acid_K)) / 0.001987)))

    return real_K, Ft_a, Ft_b, Ft_w, OD_minus, pKc_asp, pKc_glu, pKc_his


def normalize_uptake(actual, theoretical):
    denom_theor = np.subtract(theoretical[-1], actual[0])
    if denom_theor == 0:
        norm_theoretical = np.zeros_like(theoretical)
    else:
        norm_theoretical = np.subtract(theoretical, actual[0]) / denom_theor * 100

    with np.errstate(divide='ignore', invalid='ignore'):
        norm_actual = norm_theoretical * (actual / theoretical)
        norm_actual[~np.isfinite(norm_actual)] = 0

    return norm_actual, norm_theoretical


def nondecreasing(values, atol=1e-10):
    if values.size < 2:
        return True
    return bool(np.all(np.diff(values) >= -atol))


def calculate_all_hdx_data(T_target, times, peptide_starts, peptide_ends, temperature_mode):
    if len(times) == 0:
        print('T=%.3f skipped, no time grid' % T_target)
        return None
    # MBAR reweights within the sampled temperatures only; the ladder is logged in float32
    if not np.float32(T.min()) <= np.float32(T_target) <= np.float32(T.max()):
        raise SystemExit('T=%.3f lies outside the replica ladder %.3f-%.3f' % (T_target, T.min(), T.max()))

    try:
        real_K, Ft_a, Ft_b, Ft_w, OD_minus, pKc_asp, pKc_glu, pKc_his = calculate_temperature_parameters(T_target, temperature_mode)
    except Exception as exc:
        print('T=%.3f failed T param calc: %s' % (T_target, exc))
        return None

    lambda_ma = [0, -0.54, np.log10(np.power(10, -0.90 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, 0.90 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, -0.60 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, -0.90 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), -0.52, -0.22, np.log10(np.power(10, -0.80 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, -pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.91, -0.56, -0.57, -0.64, -0.58, 0, -0.47, -0.59, -0.437992278, -0.79, -0.739022273, -0.4, -0.41]
    rho_ma = [0, -0.46, np.log10(np.power(10, -0.12 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, 0.58 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, -0.27 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, 0.31 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), -0.43, 0.218176047, np.log10(np.power(10, -0.51 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, -pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.59, -0.29, -0.13, -0.28, -0.13, -0.194773472, -0.27, -0.32, -0.388518935, -0.468073126, -0.3, -0.44, -0.37]
    lambda_mb = [0, 0.62, np.log10(np.power(10, 0.69 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, 0.10 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, 0.24 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, -0.11 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), -0.235859464, -0.03, np.log10(np.power(10, 0.80 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, -0.10 - pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.73, -0.04, -0.576252728, -0.008954843, 0.49, 0, 0.06, 0.076712254, 0.37, -0.06625798, -0.701934483, -0.41, -0.27]
    rho_mb = [0, 0.55, np.log10(np.power(10, 0.60 - pD_corr) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr)) + np.power(10, -0.18 - pKc_asp) / (np.power(10, -pKc_asp) + np.power(10, -pD_corr))), np.log10(np.power(10, 0.39 - pD_corr) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr)) + np.power(10, -0.15 - pKc_glu) / (np.power(10, -pKc_glu) + np.power(10, -pD_corr))), 0.063131587, 0.17, np.log10(np.power(10, 0.83 - pD_corr) / (np.power(10, -pKc_his) + np.power(10, -pD_corr)) + np.power(10, 0.14 - pKc_his) / (np.power(10, -pKc_his) + np.power(10, -pD_corr))), -0.23, 0.12, -0.21, 0.11, 0.32, -0.24, 0.2, 0.22, 0.299550286, 0.2, -0.14, -0.11, 0.05]
    p_df = pd.DataFrame(
        {
            'aa': aa,
            'lambda_ma': lambda_ma,
            'rho_ma': rho_ma,
            'lambda_mb': lambda_mb,
            'rho_mb': rho_mb,
        }
    )

    Fa_a = []
    Fb_b = []
    Fb_w = []
    for i, s in enumerate(sequence):
        if s == 'P' or i in chain_start:
            Fa = 0
            Fb = 0
        else:
            log_a = p_df.loc[p_df['aa'] == sequence[i], 'lambda_ma'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_ma'].iloc[0]
            log_b = p_df.loc[p_df['aa'] == sequence[i], 'lambda_mb'].iloc[0] + p_df.loc[p_df['aa'] == sequence[i - 1], 'rho_mb'].iloc[0]
            if i - 1 in chain_start:
                log_a += -1.32
                log_b += 1.62
            if i in chain_end:
                log_a += 0.95
                log_b += -1.80
            Fa = np.power(10, log_a)
            Fb = np.power(10, log_b)

        Fa_a.append(Fa * D_plus * ka * Ft_a)
        Fb_b.append(Fb * OD_minus * kb * Ft_b)
        Fb_w.append(Fb * kw * Ft_w)

    Fa_a = np.asarray(Fa_a)
    Fb_b = np.asarray(Fb_b)
    Fb_w = np.asarray(Fb_w)
    k_chem = Fa_a + Fb_b + Fb_w

    k_chem_Up = k_chem[res]
    u_n = (cE0 / (T_target * kB)).flatten()
    log_w1 = mbar0._computeUnnormalizedLogWeights(u_n)
    max_log = np.max(log_w1)
    w1 = np.exp(log_w1 - max_log)
    w1 /= np.sum(w1)

    # RMSD filter: frames above the cutoff get weight 0 at this temperature (MBAR free energies keep every frame)
    rmsd_n = Rmsd[:, start_frame:].flatten()
    cutoff, rmsd_profile = hxf.rmsd_cutoff_auto(rmsd_n, w1)
    if rmsd_cutoff == 'none':
        cutoff = None
    elif rmsd_cutoff != 'auto':
        cutoff = float(rmsd_cutoff)
    kept_weight = 1.0 if cutoff is None else float(np.sum(w1[rmsd_n <= cutoff]))
    if kept_weight == 0:
        raise SystemExit('rmsd_cutoff %.2f A leaves no frame at T=%.3f' % (cutoff, T_target))
    if cutoff is not None:
        w1 = np.where(rmsd_n <= cutoff, w1, 0) / kept_weight

    # open fractions below 1/N_eff (Kish N_eff; one opening in a frame of average weight) are not resolved by the
    # sampled frames: they get 1/N_eff and are flagged at the floor, residues never seen open included. The open
    # fraction is summed directly: 1 - mean_pf cancels to 0 when the open frames carry a weight below 1e-16.
    n_eff = 1.0 / np.sum(w1 ** 2)
    open_frac = np.array([np.average(1 - PS[:, start_frame:, r].flatten(), weights=w1) for r in range(n_res)])
    mean_pf = 1 - open_frac
    # rtol 1e-3: MBAR's float32 reduced potentials leave equal-T weights unequal by ~3e-5, well below the factor 2
    # between one and two openings
    at_floor = (open_frac < 1 / n_eff) | np.isclose(open_frac, 1 / n_eff, rtol=1e-3, atol=0)
    k_obs = k_chem_Up * np.maximum(open_frac, 1 / n_eff)

    if np.min(np.subtract(k_chem_Up, k_obs)) < 0:
        print('T=%.3f skipped, k_obs > k_chem' % T_target)
        return None

    D = []
    D_theor = []
    for residue_index in range(len(sequence)):
        if residue_index in res_to_idx:
            idx = res_to_idx[residue_index]
            D.append(1 - np.exp(-k_obs[idx] * times))
            D_theor.append(1 - np.exp(-k_chem_Up[idx] * times))
        else:
            zero_curve = 1 - np.exp(0 * times)
            D.append(zero_curve)
            D_theor.append(zero_curve)

    D = np.asarray(D)
    D_theor = np.asarray(D_theor)

    if len(peptide_starts) > 0:
        D_peps = []
        D_peps_theors = []
        D_norm_peps = []
        D_norm_peps_theors = []
        for start, end in zip(peptide_starts, peptide_ends):
            start_idx = pdb_position[start]
            end_idx = pdb_position[end] + 1

            D_pep = np.sum(D[start_idx:end_idx], axis=0)
            D_pep_theor = np.sum(D_theor[start_idx:end_idx], axis=0)
            D_norm_pep, D_norm_pep_theor = normalize_uptake(D_pep, D_pep_theor)

            if not nondecreasing(D_pep) or not nondecreasing(D_pep_theor):
                print('T=%.3f skipped, peptide uptake not monotonic' % T_target)
                return None
            if not nondecreasing(D_norm_pep) or not nondecreasing(D_norm_pep_theor):
                print('T=%.3f skipped, norm peptide uptake not monotonic' % T_target)
                return None

            D_peps.append(D_pep)
            D_peps_theors.append(D_pep_theor)
            D_norm_peps.append(D_norm_pep)
            D_norm_peps_theors.append(D_norm_pep_theor)

        D_peps = np.asarray(D_peps)
        D_peps_theors = np.asarray(D_peps_theors)
        D_norm_peps = np.asarray(D_norm_peps)
        D_norm_peps_theors = np.asarray(D_norm_peps_theors)

        if np.nanmin(np.subtract(D_peps_theors, D_peps)) < 0:
            print('T=%.3f skipped, peptide uptake > theoretical' % T_target)
            return None
        if np.nanmin(np.subtract(D_norm_peps_theors, D_norm_peps)) < 0:
            print('T=%.3f skipped, norm peptide uptake > theoretical' % T_target)
            return None
    else:
        empty_shape = (0, len(times))
        D_peps = np.empty(empty_shape)
        D_peps_theors = np.empty(empty_shape)
        D_norm_peps = np.empty(empty_shape)
        D_norm_peps_theors = np.empty(empty_shape)

    D_res = np.sum(D, axis=0)
    D_res_theor = np.sum(D_theor, axis=0)
    D_norm_res, D_norm_res_theor = normalize_uptake(D_res, D_res_theor)

    if not nondecreasing(D_res) or not nondecreasing(D_res_theor):
        print('T=%.3f skipped, full-protein uptake not monotonic' % T_target)
        return None
    if not nondecreasing(D_norm_res) or not nondecreasing(D_norm_res_theor):
        print('T=%.3f skipped, norm full-protein uptake not monotonic' % T_target)
        return None
    if np.nanmin(np.subtract(D_res_theor, D_res)) < 0:
        print('T=%.3f skipped, full-protein uptake > theoretical' % T_target)
        return None
    if np.nanmin(np.subtract(D_norm_res_theor, D_norm_res)) < 0:
        print('T=%.3f skipped, norm full-protein uptake > theoretical' % T_target)
        return None

    return {
        'T_target': float(T_target),
        'real_K': float(real_K),
        'Fa_a': Fa_a,
        'Fb_b': Fb_b,
        'Fb_w': Fb_w,
        'k_chem': k_chem,
        'mean_pf_res': mean_pf,
        'k_obs_res': k_obs,
        'at_floor_res': at_floor,
        'n_eff': n_eff,
        'n_frames': w1.size,
        'rmsd_cutoff': cutoff,
        'kept_weight': kept_weight,
        'rmsd_profile': rmsd_profile,
        'D_peps': D_peps,
        'D_peps_theors': D_peps_theors,
        'D_norm_peps': D_norm_peps,
        'D_norm_peps_theors': D_norm_peps_theors,
        'D_res': D_res,
        'D_res_theor': D_res_theor,
        'D_norm_res': D_norm_res,
        'D_norm_res_theor': D_norm_res_theor,
    }


def collect_temperature_slices(T_targets, times, peptide_starts, peptide_ends, temperature_mode):
    collected = {
        'D_peps': [],
        'D_peps_theors': [],
        'D_norm_peps': [],
        'D_norm_peps_theors': [],
        'D_res': [],
        'D_res_theor': [],
        'D_norm_res': [],
        'D_norm_res_theor': [],
    }
    valid_T_targets = []

    for T_target in np.asarray(T_targets, dtype=float):
        hdx_data = calculate_all_hdx_data(T_target, times, peptide_starts, peptide_ends, temperature_mode)
        if hdx_data is None:
            continue

        valid_T_targets.append(float(T_target))
        for key in collected:
            collected[key].append(hdx_data[key])

    for key in collected:
        collected[key] = np.asarray(collected[key])

    return np.asarray(valid_T_targets, dtype=float), collected


def get_colors(n):
    if n <= 0:
        return []
    if n == 1:
        return cm.viridis(np.array([0.6]))
    return cm.viridis(np.linspace(0, 0.9, n))


def expand_residue_values(values, fill=0.0):
    expanded = np.full(len(sequence), fill, dtype=float)
    for residue_index, value in zip(res.astype(int), np.asarray(values, dtype=float)):
        if 0 <= residue_index < len(sequence):
            expanded[residue_index] = value
    return expanded


def export_percentd_feature_table(hdx_data):
    if hdx_data is None:
        return

    # dG only where the reweighted ensemble resolves it. With a binary protection state the open fraction is
    # resolved to one effective frame, so an amide within 1/ESS of either bound is censored, as in
    # helpers/calc_hdx_ht.py; it is NaN here with its flag set, and a residue without an amide is NaN unflagged.
    pf_res = np.asarray(hdx_data['mean_pf_res'], dtype=float)
    censored_res = (pf_res >= 1.0 - 1.0 / hdx_data['n_eff']) | (pf_res <= 1.0 / hdx_data['n_eff'])
    with np.errstate(divide='ignore', invalid='ignore'):
        dg_res = np.where(censored_res, np.nan, 0.001987 * hdx_data['real_K'] * np.log(pf_res / (1.0 - pf_res)))
    mean_pf = expand_residue_values(pf_res)
    k_obs = expand_residue_values(hdx_data['k_obs_res'])
    at_floor = expand_residue_values(hdx_data['at_floor_res']).astype(bool)
    cutoff = hdx_data['rmsd_cutoff']
    print('RMSD cutoff (%s) at T=%.3f: %s, weight kept %.4f; auto profile: %s'
          % (rmsd_cutoff, hdx_data['T_target'], 'none' if cutoff is None else '%.1f A' % cutoff,
             hdx_data['kept_weight'], hdx_data['rmsd_profile']['note']))
    plot_rmsd_profile(hdx_data)
    print('percentD_feats at T=%.3f: N_eff = %.0f of %d frames, %d residues at the floor (open fraction <= 1/N_eff)'
          % (hdx_data['T_target'], hdx_data['n_eff'], hdx_data['n_frames'], at_floor.sum()))
    dGhx_T = expand_residue_values(dg_res, fill=np.nan)
    censored = expand_residue_values(censored_res).astype(bool)

    feature_df = pd.DataFrame(
        {
            'res': list(sequence),
            'res_idx': np.arange(len(sequence), dtype=int),
            'pdb_chain': pdb_chain,
            'pdb_resnum': pdb_resnum,
            'Fa_a': np.asarray(hdx_data['Fa_a'], dtype=float),
            'Fb_b': np.asarray(hdx_data['Fb_b'], dtype=float),
            'Fb_w': np.asarray(hdx_data['Fb_w'], dtype=float),
            'k_chem': np.asarray(hdx_data['k_chem'], dtype=float),
            'mean_pf': mean_pf,
            'k_obs': k_obs,
            'at_floor': at_floor,
            'dGhx_T': dGhx_T,
            'censored': censored,
            'rmsd_cutoff': np.nan if cutoff is None else cutoff,
            'kept_weight': hdx_data['kept_weight'],
        }
    )
    feature_df.to_csv('{}/{}_percentD_feats.csv'.format(result_dir, pdb_id), index=False)


def plot_rmsd_profile(hdx_data):
    profile = hdx_data['rmsd_profile']
    with plt.style.context(['science', 'no-latex', 'nature']):
        fig, ax = plt.subplots(figsize=(3.5, 2.5))
        ax.plot(profile['rmsd'], profile['F'], color='black')
        if hdx_data['rmsd_cutoff'] is not None:
            ax.axvline(hdx_data['rmsd_cutoff'], color='red')
            ax.text(hdx_data['rmsd_cutoff'], 9, ' cutoff %.1f Å\n weight kept %.3f'
                    % (hdx_data['rmsd_cutoff'], hdx_data['kept_weight']), color='red', va='top')
        ax.set(xscale='log', ylim=(-0.5, 10), xlabel='CA RMSD (Å)', ylabel='F (kT)',
               title='T = %.3f, rmsd_cutoff = %s' % (hdx_data['T_target'], rmsd_cutoff))
        ax.set_xticks([t for t in (1, 2, 5, 10, 20, 50, 100) if profile['rmsd'][0] <= t <= profile['rmsd'][-1]])
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        fig.savefig('{}/{}_rmsd_profile.png'.format(result_dir, pdb_id), dpi=200)
        plt.close(fig)


def export_r_square_summary(T_targets, peptide_labels, plot_data, legacy_reference):
    if legacy_reference is None or len(T_targets) == 0 or not has_peptide_plot_data(peptide_labels, plot_data['D_norm_peps']):
        return

    reference_indices = {label: idx for idx, label in enumerate(legacy_reference['peps'])}
    mean_r2_values = []
    compared_counts = []

    for tt, T_target in enumerate(T_targets):
        peptide_r2_values = []
        for p, peptide_label in enumerate(np.asarray(peptide_labels, dtype=str)):
            reference_index = reference_indices.get(peptide_label)
            if reference_index is None:
                continue

            sim_curve = np.asarray(plot_data['D_norm_peps'][tt, p], dtype=float).reshape(-1)
            exp_curve = np.asarray(legacy_reference['d_norm_peps'][reference_index], dtype=float).reshape(-1)
            curve_size = min(sim_curve.size, exp_curve.size)
            if curve_size < 2:
                continue

            sim_curve = sim_curve[:curve_size]
            exp_curve = exp_curve[:curve_size]
            finite_mask = np.isfinite(sim_curve) & np.isfinite(exp_curve)
            if np.count_nonzero(finite_mask) < 2:
                continue

            try:
                r_value = sp.stats.linregress(sim_curve[finite_mask], exp_curve[finite_mask]).rvalue
                peptide_r2_values.append(r_value ** 2)
            except ValueError:
                continue

        compared_counts.append(len(peptide_r2_values))
        if peptide_r2_values:
            mean_r2_values.append(float(np.nanmean(peptide_r2_values)))
        else:
            mean_r2_values.append(np.nan)

    r_square_df = pd.DataFrame(
        {
            'T_target': np.asarray(T_targets, dtype=float),
            'mean_r_square': np.asarray(mean_r2_values, dtype=float),
            'num_peptides_compared': np.asarray(compared_counts, dtype=int),
        }
    )
    r_square_df.to_csv('{}/{}_r_square.csv'.format(result_dir, pdb_id), index=False)


def has_peptide_plot_data(peptide_labels, uptake_plot):
    return len(peptide_labels) > 0 and getattr(uptake_plot, 'ndim', 0) >= 3 and uptake_plot.shape[0] > 0 and uptake_plot.shape[1] > 0


def has_full_protein_plot_data(uptake_plot):
    return getattr(uptake_plot, 'ndim', 0) >= 2 and uptake_plot.shape[0] > 0


def plot_peptide_pdf(output_path, times, T_targets, peptide_labels, peptide_starts, peptide_ends, uptake_plot, theor_plot, ylabel, title_mode, exp_df=None):
    pdf_pages = pdf.PdfPages(output_path)

    if not has_peptide_plot_data(peptide_labels, uptake_plot):
        print('skip %s, no peptide data' % output_path)
        pdf_pages.close()
        return

    colors = get_colors(len(T_targets))
    for p, peptide_label in enumerate(peptide_labels):
        fig = plt.figure()
        ax = plt.subplot(111)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = sans_serif_fonts

        if np.isnan(uptake_plot[:, p]).any() or np.isnan(theor_plot[:, p]).any():
            plt.close()
            continue

        for tt, (T_target, uptake, theoretical) in enumerate(zip(T_targets, uptake_plot[:, p], theor_plot[:, p])):
            color = colors[tt]
            ax.plot(times, uptake, label='T = {:.3f} Uptake'.format(T_target), color=color)
            ax.plot(times, theoretical, label='T = {:.3f} Theoretical'.format(T_target), linestyle='dashed', color=color)

        if exp_df is not None and not exp_df.empty:
            start = peptide_starts[p]
            end = peptide_ends[p]
            peptide_exp_data = exp_df[(exp_df['Start'] == start) & (exp_df['End'] == end)]
            if not peptide_exp_data.empty:
                marker = 'o' if ylabel == 'Normalized %D' else 'x'
                color = 'red' if ylabel == 'Normalized %D' else 'green'
                label = 'Experimental ({})'.format(protein_state)
                if ylabel == 'D':
                    label = 'Experimental ({}, %D)'.format(protein_state)
                ax.scatter(peptide_exp_data['Deut Time (sec)'], peptide_exp_data['%D'], label=label, color=color, zorder=10, marker=marker)

        ax.set_xscale('log')
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=10))
        ax.set_xlabel('Log Time (s)')
        ax.set_ylabel(ylabel)
        if ylabel == 'Normalized %D':
            ax.set_ylim(0, 100)

        if ylabel == 'D':
            title_prefix = 'D Uptake Prediction'
        else:
            title_prefix = '%D Uptake Prediction'

        if title_mode == 'legacy':
            ax.set_title('{} for {} at Upside T Slices'.format(title_prefix, peptide_label))
        else:
            ax.set_title('{} for res {}-{} (Optimal T)'.format(title_prefix, peptide_starts[p], peptide_ends[p]))

        plt.legend()
        plt.tight_layout()
        pdf_pages.savefig(fig, dpi=300, bbox_inches='tight')
        plt.close()

    pdf_pages.close()


def plot_full_protein_png(output_path, times, T_targets, uptake_plot, theor_plot, ylabel, title):
    fig = plt.figure()
    ax = plt.subplot(111)
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = sans_serif_fonts

    if uptake_plot.shape[0] == 0:
        print('skip %s, no full-protein data' % output_path)
        plt.close()
        return

    colors = get_colors(len(T_targets))
    for tt, (T_target, uptake, theoretical) in enumerate(zip(T_targets, uptake_plot, theor_plot)):
        color = colors[tt]
        ax.plot(times, uptake, label='T = {:.3f}'.format(T_target), color=color)
        ax.plot(times, theoretical, linestyle='dashed', color=color if len(T_targets) == 1 else 'grey')

    ax.set_xscale('log')
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=10))
    ax.set_xlabel('Log Time (s)')
    ax.set_ylabel(ylabel)
    if ylabel == 'Normalized %D':
        ax.set_ylim(0, 100)
    ax.set_title(title)

    fontP = FontProperties()
    fontP.set_size('x-small')
    box = ax.get_position()
    ax.set_position([box.x0, box.y0, box.width * 0.8, box.height])
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.5), ncol=1, prop=fontP, columnspacing=0.8)

    plt.savefig(output_path)
    plt.close()


def export_legacy_outputs(times, peptide_labels, peptide_starts, peptide_ends, T_targets, plot_data):
    has_peptide_data = has_peptide_plot_data(peptide_labels, plot_data['D_peps'])
    has_full_protein_data = has_full_protein_plot_data(plot_data['D_res'])

    if not has_peptide_data and not has_full_protein_data:
        print('legacy workflow: no output')
        return

    if has_peptide_data:
        export_peptide_ids('{}/{}_pep_ids.csv'.format(result_dir, pdb_id), peptide_starts, peptide_ends, peptide_labels)

        plot_peptide_pdf(
            fig_dir + '/D_uptake_{}.pdf'.format(pdb_id),
            times,
            T_targets,
            peptide_labels,
            peptide_starts,
            peptide_ends,
            plot_data['D_peps'],
            plot_data['D_peps_theors'],
            'D',
            'legacy',
        )
        plot_peptide_pdf(
            fig_dir + '/D_uptake_norm_{}.pdf'.format(pdb_id),
            times,
            T_targets,
            peptide_labels,
            peptide_starts,
            peptide_ends,
            plot_data['D_norm_peps'],
            plot_data['D_norm_peps_theors'],
            'Normalized %D',
            'legacy',
        )
    else:
        if skip_experiment_data:
            print('skip_experiment_data enabled, skipping peptide exports')
        else:
            print('no peptide defs, skipping peptide exports')

    if has_full_protein_data:
        plot_full_protein_png(
            fig_dir + '/D_uptake.png',
            times,
            T_targets,
            plot_data['D_res'],
            plot_data['D_res_theor'],
            'D',
            'D Uptake Prediction at Upside T Slices',
        )
        plot_full_protein_png(
            fig_dir + '/D_uptake_norm.png',
            times,
            T_targets,
            plot_data['D_norm_res'],
            plot_data['D_norm_res_theor'],
            'Normalized %D',
            '%D Uptake Prediction at Upside T Slices',
        )
    else:
        print('no full-protein legacy uptake data')

    if single_T and len(T_targets) == 1 and has_full_protein_data:
        if has_peptide_data:
            np.save('{}/{}_percentD_peps.npy'.format(result_dir, pdb_id), peptide_labels)
            np.save('{}/{}_percentD_time_peps.npy'.format(result_dir, pdb_id), np.log10(times))
            np.save('{}/{}_percentD_d_norm_peps.npy'.format(result_dir, pdb_id), plot_data['D_norm_peps'][0])
            np.save('{}/{}_percentD_d_norm_theor.npy'.format(result_dir, pdb_id), plot_data['D_norm_peps_theors'][0])

        with open('{}/{}_percentD.csv'.format(result_dir, pdb_id), 'w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(np.log10(times))
            writer.writerow(plot_data['D_norm_res'][0])
            writer.writerow(plot_data['D_norm_res_theor'][0])


def export_experimental_outputs(times, peptide_labels, peptide_starts, peptide_ends, T_targets, plot_data, exp_df):
    has_peptide_data = has_peptide_plot_data(peptide_labels, plot_data['D_peps'])
    has_full_protein_data = has_full_protein_plot_data(plot_data['D_res'])

    if not has_peptide_data and not has_full_protein_data:
        print('exp workflow: no output')
        return

    if has_peptide_data:
        plot_peptide_pdf(
            fig_dir + '/D_uptake_{}_EXP.pdf'.format(pdb_id),
            times,
            T_targets,
            peptide_labels,
            peptide_starts,
            peptide_ends,
            plot_data['D_peps'],
            plot_data['D_peps_theors'],
            'D',
            'exp',
            exp_df=exp_df,
        )
        plot_peptide_pdf(
            fig_dir + '/D_uptake_norm_{}_EXP.pdf'.format(pdb_id),
            times,
            T_targets,
            peptide_labels,
            peptide_starts,
            peptide_ends,
            plot_data['D_norm_peps'],
            plot_data['D_norm_peps_theors'],
            'Normalized %D',
            'exp',
            exp_df=exp_df,
        )
    else:
        print('no peptide defs, skipping exp peptide exports')

    if has_full_protein_data:
        plot_full_protein_png(
            fig_dir + '/D_uptake_EXP.png',
            times,
            T_targets,
            plot_data['D_res'],
            plot_data['D_res_theor'],
            'D',
            'D Uptake Prediction at Optimal T = {:.3f}'.format(T_targets[0]),
        )
        plot_full_protein_png(
            fig_dir + '/D_uptake_norm_EXP.png',
            times,
            T_targets,
            plot_data['D_norm_res'],
            plot_data['D_norm_res_theor'],
            'Normalized %D',
            '%D Uptake Prediction at Optimal T = {:.3f}'.format(T_targets[0]),
        )
    else:
        print('no full-protein exp uptake data')

    if has_peptide_data:
        np.save('{}/{}_percentD_peps_EXP.npy'.format(result_dir, pdb_id), peptide_labels)
        np.save('{}/{}_percentD_time_peps_EXP.npy'.format(result_dir, pdb_id), np.log10(times))
        np.save('{}/{}_percentD_d_norm_peps_EXP.npy'.format(result_dir, pdb_id), plot_data['D_norm_peps'][0])
        np.save('{}/{}_percentD_d_norm_theor_EXP.npy'.format(result_dir, pdb_id), plot_data['D_norm_peps_theors'][0])

    if has_full_protein_data:
        with open('{}/{}_percentD_EXP.csv'.format(result_dir, pdb_id), 'w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(np.log10(times))
            writer.writerow(plot_data['D_norm_res'][0])
            writer.writerow(plot_data['D_norm_res_theor'][0])


legacy_times, legacy_pep_starts, legacy_pep_ends, legacy_pep_labels = load_legacy_inputs()
if len(legacy_times) == 0:
    legacy_times = build_default_time_grid()
    if skip_experiment_data:
        print('using default time grid (skip_experiment_data)')
    else:
        print('legacy time grid unavailable, using default')

exp_df = load_experimental_data()
exp_pep_starts, exp_pep_ends, exp_pep_labels = build_experimental_peptides(exp_df)

# mbar

kB = 1.0
T_mean = np.mean(Ts[:, start_frame:], axis=1)
beta = kB * T_mean ** (-1)

# Reference the energies to their pooled mean before building the reduced potentials. MBAR is exactly
# invariant to one constant C shared by every state (f_k shifts by -beta_k*C, and the exp(beta_target*C)
# picked up by each weight cancels in the normalisation), but the subtraction is required for a hybrid
# trajectory: its Energy.npy is the full coupled-system potential, ~-7.6e3 E_up for a protein plus a
# lipid environment, so beta*U reaches ~-1.2e4, exp(-u) overflows and the solver silently returns its
# initial guess f_k = 0 -- which makes every weight equal, so a flat average over the pooled ladder is
# reported as a reweighted ensemble. Protein-only energies are O(1e2-1e3) and unaffected.
cE0 = Pot[:, start_frame:]
cE0 = cE0 - float(np.mean(cE0))

FN = cE0[0].size
FNs = np.zeros([n_rep], np.int32) + FN
reducedPot0 = np.zeros([n_rep, n_rep, FN], np.float32)
for k in range(n_rep):
    for l in range(n_rep):
        reducedPot0[k, l] = beta[l] * cE0[k]
mbar0 = pymbar.MBAR(reducedPot0, FNs, verbose=True)

# legacy workflow

legacy_valid_T_targets, legacy_plot_data = collect_temperature_slices(
    legacy_T_range,
    legacy_times,
    legacy_pep_starts,
    legacy_pep_ends,
    'legacy',
)
export_legacy_outputs(
    legacy_times,
    legacy_pep_labels,
    legacy_pep_starts,
    legacy_pep_ends,
    legacy_valid_T_targets,
    legacy_plot_data,
)
legacy_reference = load_legacy_reference_curves()
export_r_square_summary(legacy_valid_T_targets, legacy_pep_labels, legacy_plot_data, legacy_reference)
if single_T and len(legacy_valid_T_targets) == 1:
    export_percentd_feature_table(calculate_all_hdx_data(legacy_valid_T_targets[0], legacy_times, legacy_pep_starts, legacy_pep_ends, 'legacy'))

# experimental optimization workflow

exp_times = build_default_time_grid()


def calculate_total_error(T_target):
    hdx_data = calculate_all_hdx_data(T_target, exp_times, exp_pep_starts, exp_pep_ends, 'exp')
    if hdx_data is None:
        return 1e99

    total_squared_error = 0.0
    D_norm_peps = hdx_data['D_norm_peps']

    for p in range(len(exp_pep_labels)):
        if exp_pep_starts[p] <= T_fit_exclude_through:
            continue

        peptide_exp_data = exp_df[(exp_df['Start'] == exp_pep_starts[p]) & (exp_df['End'] == exp_pep_ends[p])]
        if peptide_exp_data.empty:
            continue

        try:
            sim_curve_interp = interp1d(
                exp_times,
                D_norm_peps[p],
                kind='linear',
                bounds_error=False,
                fill_value=(D_norm_peps[p][0], D_norm_peps[p][-1]),
            )
        except Exception as exc:
            print('interp failed peptide %s-%s T=%.3f: %s' % (exp_pep_starts[p], exp_pep_ends[p], T_target, exc))
            continue

        exp_times_sec = peptide_exp_data['Deut Time (sec)'].values
        exp_uptake_pct = peptide_exp_data['%D'].values
        sim_uptake_at_exp_times = sim_curve_interp(exp_times_sec)
        total_squared_error += np.sum((sim_uptake_at_exp_times - exp_uptake_pct) ** 2)

    print('T=%.5f error=%.2f' % (T_target, total_squared_error))
    return total_squared_error


if not exp_df.empty and len(exp_pep_labels) > 0:
    if not np.any(np.asarray(exp_pep_starts) > T_fit_exclude_through):
        raise SystemExit('every peptide starts at or before residue %d (T_fit_exclude_through): no data for the temperature fit'
                         % T_fit_exclude_through)
    print('optimizing T on the peptides starting after residue %d...' % T_fit_exclude_through)

    opt_result = minimize_scalar(
        calculate_total_error,
        bounds=(max(T_search_range[0], T.min()), min(T_search_range[1], T.max())),
        method='bounded',
        options={'xatol': 1e-3},
    )

    T_optimal = float(opt_result.x)
    print('T_optimal = %.5f, min_error = %.2f' % (T_optimal, opt_result.fun))

    exp_valid_T_targets, exp_plot_data = collect_temperature_slices(
        np.array([T_optimal]),
        exp_times,
        exp_pep_starts,
        exp_pep_ends,
        'exp',
    )
    export_experimental_outputs(
        exp_times,
        exp_pep_labels,
        exp_pep_starts,
        exp_pep_ends,
        exp_valid_T_targets,
        exp_plot_data,
        exp_df,
    )
else:
    if skip_experiment_data:
        print('skip_experiment_data enabled, skipping optimization')
    else:
        print('no exp data or peptides, skipping optimization')

print('done.')
