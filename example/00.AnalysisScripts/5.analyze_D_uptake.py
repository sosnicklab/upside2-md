#!/usr/bin/env python

import csv, glob, os, runpy

import matplotlib
if 'MPLBACKEND' not in os.environ:
    matplotlib.use('Agg')

analysis_mode = os.environ.get('analysis_mode', 'uptake').strip().lower()
if analysis_mode == 'dg_summary':
    runpy.run_module('helpers.analyze_hdx_summary', run_name='__main__')
    raise SystemExit(0)
if analysis_mode == 'compare_hxms':
    runpy.run_module('helpers.compare_d_uptake_hxms', run_name='__main__')
    raise SystemExit(0)
if analysis_mode != 'uptake':
    raise SystemExit('unsupported analysis_mode: %s' % analysis_mode)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf as pdf
from matplotlib.font_manager import FontProperties
import scienceplots  # noqa: F401, registers the 'science' styles

from helpers.function import normalize_se, select_state_file
from helpers import hxfunctions_clean as hxf

sans_serif_fonts = ['Arial', 'DejaVu Sans', 'Liberation Sans', 'Helvetica']

pdb_id      = os.environ.get('pdb_id', 'glpG-RKRK-79HIS')  # checkme
sim_id      = os.environ.get('sim_id', 'memb_test')  # checkme

primary_pdb_id = pdb_id
HXMS_method = os.environ.get('HXMS_method', 'stretch_exp')  # checkme
protein_state = os.environ.get('protein_state', 'pd9')  # checkme

work_dir         = './'
SIM_STATE        = 'Upside'

pdb_input_env = os.environ.get('pdb_ids')
if pdb_input_env:
    pdb_input = [item.strip() for item in pdb_input_env.replace(',', ' ').split() if item.strip()]
else:
    pdb_input = [
        pdb_id,
    ]

pdb_ids = np.array(pdb_input)

output_dir = "{}/outputs".format(work_dir)
pdb_dir    = "{}/pdb".format(work_dir)
fig_dir    = "results"

result_dirs = []
for pdb_id in pdb_ids:
    result_dir = "{}/results".format(work_dir)
    result_dirs.append(result_dir)


def load_optional_array(path, description):
    try:
        return np.load(path)
    except FileNotFoundError:
        print('%s not found: %s' % (description, path))
    except Exception as exc:
        print('failed to load %s (%s): %s' % (description, path, exc))
    return None


def load_optional_percentd_csv(result_dir, pdb_id):
    path = '{}/{}_percentD.csv'.format(result_dir, pdb_id)
    try:
        with open(path, 'r', encoding='utf-8-sig') as f:
            rows = csv.reader(f)

            time_row = []
            d_norm_row = []
            for i, row in enumerate(rows):
                if i == 0:
                    time_row = row
                elif i == 1:
                    d_norm_row = row
                else:
                    break
    except FileNotFoundError:
        return [], []
    except Exception as exc:
        print('failed to load percentD csv (%s): %s' % (path, exc))
        return [], []

    return time_row, d_norm_row


def load_optional_peptide_ids(path, description):
    try:
        with open(path, 'r', encoding='utf-8-sig') as f:
            rows = list(csv.reader(f))
    except FileNotFoundError:
        print('%s not found: %s' % (description, path))
        return None, None, None
    except Exception as exc:
        print('failed to load %s (%s): %s' % (description, path, exc))
        return None, None, None

    if len(rows) < 3:
        print('%s incomplete: %s' % (description, path))
        return None, None, None

    return np.array(rows[0]), np.array(rows[1]), np.array(rows[2])


def load_experimental_reference():
    base = '%s/%s' % (output_dir, sim_id)
    matches_map = {}
    for suffix, desc in [
        ('_peps_*.npy', 'experimental peptide list'),
        ('_time_peps_*.npy', 'experimental peptide time grid'),
        ('_d_norm_peps_*.npy', 'experimental peptide uptake curves'),
        ('_d_norm_theor_*.npy', 'experimental theoretical uptake curves'),
    ]:
        matches = glob.glob('%s/%s_%s%s%s.npy' % (base, primary_pdb_id, HXMS_method, suffix.replace('*', ''), protein_state))
        if not matches:
            matches = glob.glob('%s/%s_%s%s' % (base, primary_pdb_id, HXMS_method, suffix))
        if not matches:
            print('%s not found in %s' % (desc, base))
            return None
        matches_map[suffix] = select_state_file(matches, protein_state, desc)

    peps_hxms = np.load(matches_map['_peps_*.npy'])
    time_peps_hxms = np.load(matches_map['_time_peps_*.npy'])
    d_norm_peps_hxms = np.load(matches_map['_d_norm_peps_*.npy'])
    d_norm_theor_hxms = np.load(matches_map['_d_norm_theor_*.npy'])
    pep_start, pep_end, pep_id = load_optional_peptide_ids(
        '{}/{}/{}_pep_ids.csv'.format(output_dir, sim_id, primary_pdb_id),
        'experimental peptide IDs',
    )

    required = [peps_hxms, time_peps_hxms, d_norm_peps_hxms, d_norm_theor_hxms, pep_start, pep_end, pep_id]
    if any(item is None for item in required):
        return None

    return {
        'peps_HXMS': peps_hxms,
        'time_peps_HXMS': time_peps_hxms,
        'd_norm_peps_HXMS': d_norm_peps_hxms,
        'd_norm_theor_HXMS': d_norm_theor_hxms,
        'pep_start': pep_start,
        'pep_end': pep_end,
        'pep_id': pep_id,
    }


def load_upside_peptide_outputs(result_dir, pdb_id):
    pep = load_optional_array('{}/{}_percentD_peps.npy'.format(result_dir, pdb_id), 'simulation peptide list')
    time_pep = load_optional_array('{}/{}_percentD_time_peps.npy'.format(result_dir, pdb_id), 'simulation peptide time grid')
    d_norm_pep = load_optional_array('{}/{}_percentD_d_norm_peps.npy'.format(result_dir, pdb_id), 'simulation peptide uptake curves')
    d_norm_theor = load_optional_array('{}/{}_percentD_d_norm_theor.npy'.format(result_dir, pdb_id), 'simulation theoretical uptake curves')

    required = [pep, time_pep, d_norm_pep, d_norm_theor]
    if any(item is None for item in required):
        return None

    return {
        'peps': pep,
        'time_peps': time_pep,
        'd_norm_peps': d_norm_pep,
        'd_norm_theor': d_norm_theor,
    }


def simulate_cooperativity(exp, points, feats):
    """Run Upside through the experiment's procedure. For each peptide of exp: %D at its measured times,
    100 * mean(1 - exp(-f kchem t)) over the exchanging residues, with the open fraction f = k_obs / k_chem from
    4.calc_D_uptake.py and kchem at the experiment's pD and T; all-D reference 100%, no forward exchange; then
    hxf.fit_peptide with the experiment's fit window. Peptides with residues missing from the simulation are skipped.
    Peptides with every exchanging residue at the 1/N_eff open-fraction floor are not kept: their beta_rel = 1 and
    dG_eff = RT ln N_eff follow from the floor."""
    sequence = ''.join(feats['res'])
    pD, T = exp['pD_corr'].iloc[0], exp['temperature_K'].iloc[0]
    t_min, t_cut = exp['t_min_s'].iloc[0], exp['t_cut_s'].iloc[0]
    kchem = hxf.getkchem(sequence, pD, T)
    k_chem_sim = feats['k_chem'].to_numpy()
    open_frac = np.divide(feats['k_obs'].to_numpy(), k_chem_sim, out=np.zeros(len(feats)), where=k_chem_sim > 0)
    at_floor = feats['at_floor'].to_numpy(bool)
    records, sim_points, missing = [], [], []
    for row in exp.itertuples():
        if sequence[row.start - 1:row.end] != row.sequence:
            raise SystemExit('peptide %s at %d-%d does not match the simulated sequence' % (row.sequence, row.start, row.end))
        idx = np.arange(row.start + 1, row.end)
        idx = idx[kchem[idx] > 0]
        if np.any(open_frac[idx] == 0):
            missing.append('%d-%d' % (row.start, row.end))
            continue
        pts = points[(points['state'] == row.state) & (points['start'] == row.start) & (points['end'] == row.end)]
        t = pts['time_s'].to_numpy(float)
        d = 100 * np.mean(1 - np.exp(-np.outer(t, open_frac[idx] * kchem[idx])), axis=1)
        rec, sim_pts = hxf.fit_peptide(t, d, 100.0, 0.0, kchem[idx], T, t_min, t_cut)
        n_at_floor = int(at_floor[idx].sum())
        if n_at_floor == idx.size:
            rec['kept'] = False
        peptide = dict(state=SIM_STATE, start=row.start, end=row.end, sequence=row.sequence)
        records.append(dict(peptide, **rec, n_at_floor=n_at_floor))
        sim_points.append(sim_pts.assign(**peptide))
    if missing:
        print('skipped %d peptides with residues missing from the simulation: %s' % (len(missing), ', '.join(missing)))
    sim = pd.DataFrame(records).assign(pD_corr=pD, temperature_K=T, t_min_s=t_min, t_cut_s=t_cut)
    sim_points = pd.concat(sim_points, ignore_index=True)[['state', 'start', 'end', 'sequence', 'time_s', 'D', 'D_norm', 'fit']]
    return sim, sim_points


def compare_cooperativity():
    """Fit Upside with the experiment's procedure for the peptides of protein_state, write
    results/<pdb>_upside_cooperativity.csv and _points.csv (read by 7.plot_cooperativity.py), and compare beta_rel
    and dG_eff of the peptides kept in both."""
    exp_path = '{}/{}/{}_cooperativity.csv'.format(output_dir, sim_id, primary_pdb_id)
    feats_path = '{}/{}_percentD_feats.csv'.format(result_dirs[0], primary_pdb_id)
    for path in (exp_path, feats_path):
        if not os.path.isfile(path):
            print('%s not found, skipping cooperativity comparison' % path)
            return

    exp = pd.read_csv(exp_path)
    states = exp['state'].unique().tolist()
    exp = exp[exp['state'] == protein_state]
    if exp.empty:
        print('no peptides for protein_state=%s (states: %s), skipping cooperativity comparison' % (protein_state, states))
        return
    points = pd.read_csv(exp_path.replace('_cooperativity.csv', '_cooperativity_points.csv'))
    sim, sim_points = simulate_cooperativity(exp, points, pd.read_csv(feats_path))
    sim.to_csv('{}/{}_upside_cooperativity.csv'.format(fig_dir, primary_pdb_id), index=False)
    sim_points.to_csv('{}/{}_upside_cooperativity_points.csv'.format(fig_dir, primary_pdb_id), index=False)
    print('%s at %s time points: %d peptides, %d fitted, %d kept' % (SIM_STATE, protein_state, len(sim), sim['fitted'].sum(), sim['kept'].sum()))

    comp = exp.merge(sim, on=['start', 'end', 'sequence', 'n_hx'], suffixes=('_exp', '_sim'))
    columns = ['start', 'end', 'sequence', 'n_hx', 'n_at_floor', 'kept_exp', 'kept_sim']
    for key in ('beta_rel', 'dG_eff'):
        columns += [key + '_exp', key + '_err_exp', key + '_sim', key + '_err_sim']
    comp = comp[columns]
    comp.to_csv('{}/{}_cooperativity_compare.csv'.format(fig_dir, primary_pdb_id), index=False)

    both = comp[comp['kept_exp'] & comp['kept_sim']]
    clean = both['n_at_floor'] == 0
    with plt.style.context(['science', 'no-latex', 'nature']):
        fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.8))
        for ax, key, label in [(axes[0], 'beta_rel', r'$\beta_{rel}$'), (axes[1], 'dG_eff', r'$\Delta G_{eff}$ (kcal/mol)')]:
            x, y = both[key + '_exp'], both[key + '_sim']
            xerr, yerr = both[key + '_err_exp'], both[key + '_err_sim']
            ax.errorbar(x[clean], y[clean], xerr=xerr[clean], yerr=yerr[clean], fmt='o', color='black', ms=3, lw=0.5,
                        label='open fraction resolved')
            ax.errorbar(x[~clean], y[~clean], xerr=xerr[~clean], yerr=yerr[~clean], fmt='o', color='red', mfc='none', ms=3,
                        lw=0.5, label='contains residues at the 1/N_eff floor')
            lim = [0, max(x.max(), y.max(), 0.1) * 1.1]
            ax.plot(lim, lim, '--', color='gray', lw=0.5)
            r = np.corrcoef(x, y)[0, 1] if len(both) > 2 else np.nan
            ax.set_title('r = %.2f (n = %d)' % (r, len(both)))
            ax.set_xlabel('HX-MS ' + label)
            ax.set_ylabel('Upside ' + label)
        axes[0].legend(fontsize=5, loc='upper left')
        fig.suptitle('{} {}, peptides kept in both'.format(primary_pdb_id, protein_state))
        fig.tight_layout()
        fig.savefig('{}/{}_cooperativity_compare.pdf'.format(fig_dir, primary_pdb_id))
        plt.close(fig)
    print('cooperativity comparison: %d peptides kept in both (%d experiment only, %d %s only), %d with residues at the floor'
          % (len(both), (comp['kept_exp'] & ~comp['kept_sim']).sum(), (~comp['kept_exp'] & comp['kept_sim']).sum(),
             SIM_STATE, (~clean).sum()))


def compare_uptake_curves():
    experimental_reference = load_experimental_reference()
    if experimental_reference is None:
        print('HXMS ref files unavailable, skipping comparison')
        return
    
    peps_HXMS = experimental_reference['peps_HXMS']
    time_peps_HXMS = experimental_reference['time_peps_HXMS']
    d_norm_peps_HXMS = experimental_reference['d_norm_peps_HXMS']
    d_norm_theor_HXMS = experimental_reference['d_norm_theor_HXMS']
    pep_start = experimental_reference['pep_start']
    pep_end = experimental_reference['pep_end']
    pep_id = experimental_reference['pep_id']
    
    # D uptake Upside predictions across proteins/protein domains
    times = []
    d_norms = []
    whole_protein_pdb_ids = []
    
    # D uptake Upside predictions for experimental peptides
    loaded_pdb_ids = []
    loaded_result_dirs = []
    peps = []
    peps_seq = np.array([])
    time_peps = []
    d_norm_peps = []
    d_norm_peps_theors = []
    for p, (pdb_id, result_dir) in enumerate(zip(pdb_ids, result_dirs)):
        time_row, d_norm_row = load_optional_percentd_csv(result_dir, pdb_id)
        if len(time_row) > 0 and len(d_norm_row) > 0:
            times.append(time_row)
            d_norms.append(d_norm_row)
            whole_protein_pdb_ids.append(pdb_id)
    
        upside_outputs = load_upside_peptide_outputs(result_dir, pdb_id)
        if upside_outputs is None:
            continue
    
        loaded_pdb_ids.append(pdb_id)
        loaded_result_dirs.append(result_dir)
        peps.append(upside_outputs['peps'])
        peps_seq = np.concatenate([peps_seq, upside_outputs['peps']])
        time_peps.append(upside_outputs['time_peps'])
        d_norm_peps.append(upside_outputs['d_norm_peps'])
        d_norm_peps_theors.append(upside_outputs['d_norm_theor'])
    
    if len(peps) == 0:
        print('no sim peptide uptake outputs, skipping comparison')
        return
    
    # identifiers for Upside peptides
    #pep_starts = np.array([])
    #pep_ends = np.array([])
    #pep_ids = np.array([])
    #for p, (pdb_id, result_dir) in enumerate(zip(pdb_ids, result_dirs)):
        #with open('{}/{}_pep_ids.csv'.format(result_dir, pdb_id), 'r', encoding='utf-8-sig') as f:
            #rows = csv.reader(f)
    
            #start_row = []
            #end_row = []
            #pep_row = []
            #for i, row in enumerate(rows):
                #if i == 0:
                    #start_row = row
    
                #elif i == 1:
                    #end_row = row
    
                #elif i == 2:
                    #pep_row = row
    
                #else:
                    #break
    
        #pep_starts = np.concatenate([pep_starts, np.array(start_row)])
        #pep_ends = np.concatenate([pep_ends, np.array(end_row)])
        #pep_ids = np.concatenate([pep_ids, np.array(pep_row)])
    
    # compare D uptake at peptide level
    
    # build dataframe of experimental start and stop indices for peptides
    pep_exp = {"peps": pep_id, "pep_starts": pep_start, "pep_ends": pep_end}
    pep_exp_df = pd.DataFrame(pep_exp)
    
    # normalize the stretched exponential data
    d_norms_HXMS = normalize_se(d_norm_peps_HXMS)
    
    # build dataframe of D uptakes for experimental peptides
    HXMS = {"peps": peps_HXMS, "d_norms_HXMS": d_norms_HXMS, "d_theor_HXMS": d_norm_theor_HXMS.tolist()}
    HXMS_df = pd.DataFrame(HXMS)
    
    # build dataframe of computational start and stop indices for peptides
    #pep_ind = {"peps": pep_ids, "pep_starts": pep_starts, "pep_ends": pep_ends}
    #pep_ind_df = pd.DataFrame(pep_ind)
    
    # build dataframe of D uptakes for computational peptides
    Up_dfs = []
    for p, (p_id_Up, time_pep, d_norm_Up, d_norm_theor) in enumerate(zip(peps, time_peps, d_norm_peps, d_norm_peps_theors)):
    
        # normalize the stretched exponential data
        d_norms_theor = normalize_se(d_norm_theor)
        d_norms_Up = normalize_se(d_norm_Up)
    
        # get dataframes of D uptakes for each protein/domain
        Up = {"peps": p_id_Up, "time_peps": [time_pep for i in enumerate(p_id_Up)], "d_norms_Up": d_norms_Up, "d_norms_theor": d_norms_theor}
        #Up = {"peps": p_id_Up, "time_peps": [time_pep for i in enumerate(p_id_Up)], "d_norms_Up": d_norm_Up.tolist(), "d_norms_theor": d_norm_theor.tolist()}
        Up_df = pd.DataFrame(Up)
        Up_dfs.append(Up_df)
    
    # append dataframes for all protein domains
    Up_dfs = pd.concat(Up_dfs)
    
    # merge dataframes of experimental and computational peptides
    merge_df = pd.merge(pep_exp_df, HXMS_df, on="peps")
    merge_dfs = pd.merge(merge_df, Up_dfs, on="peps")
    
    if merge_dfs.empty:
        print('no overlapping peptides between HXMS and sim, skipping comparison')
        return
    
    # plot D uptake curves
    
    maxv = 100
    minv = 0
    
    # plot Upside predicted uptake curves
    if len(times) > 0:
        fig = plt.figure()
        ax = plt.subplot(111)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = sans_serif_fonts
    
        plotted_any = False
        for pdb_label, time_row, d_norm_row in zip(whole_protein_pdb_ids, times, d_norms):
            log_times = np.asarray(time_row, dtype=float)
            d_norm_values = np.asarray(d_norm_row, dtype=float)
            mask = np.isfinite(log_times) & np.isfinite(d_norm_values)
            if np.count_nonzero(mask) == 0:
                continue
    
            x_values = np.power(10.0, log_times[mask])
            y_values = d_norm_values[mask]
            order = np.argsort(x_values)
            ax.plot(x_values[order], y_values[order], label='{}'.format(pdb_label))
            plotted_any = True
    
        if plotted_any:
            ax.set_xscale('log')
            ax.set_ylim(minv, maxv)
            ax.set_xlabel('Time (s)')
            ax.set_ylabel('Normalized %D')
            ax.set_title('Upside %D Uptake Across Protein Domains')
    
            fontP = FontProperties()
            fontP.set_size('x-small')
    
            box = ax.get_position()
            ax.set_position([box.x0, box.y0, box.width * 0.8, box.height])
            ax.legend(loc='center left', bbox_to_anchor=(1, 0.5), ncol=1, prop=fontP, columnspacing=0.8)
            plt.savefig(fig_dir + '/D_uptake_Upside_{}.png'.format(primary_pdb_id), dpi=300, bbox_inches='tight')
    
        plt.close()
    
    # plot D uptake for HX-MS vs. Upside at peptide-level
    pdf_d = pdf.PdfPages(fig_dir + '/D_uptake_compare_{}.pdf'.format(primary_pdb_id))
    plotted_compare = False
    for row in merge_dfs.itertuples(index=False):
        exp_time = np.asarray(time_peps_HXMS)
        exp_uptake = np.asarray(row.d_norms_HXMS)
        exp_theory = np.asarray(row.d_theor_HXMS)
        sim_time = np.asarray(row.time_peps)
        sim_uptake = np.asarray(row.d_norms_Up)
        sim_theory = np.asarray(row.d_norms_theor)
    
        exp_mask = np.isfinite(exp_time) & np.isfinite(exp_uptake)
        sim_mask = np.isfinite(sim_time) & np.isfinite(sim_uptake)
        if np.count_nonzero(exp_mask) == 0 or np.count_nonzero(sim_mask) == 0:
            continue
    
        fig = plt.figure()
        ax = plt.subplot(111)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = sans_serif_fonts
    
        exp_x = np.power(10.0, exp_time[exp_mask])
        sim_x = np.power(10.0, sim_time[sim_mask])
        exp_order = np.argsort(exp_x)
        sim_order = np.argsort(sim_x)
    
        ax.plot(exp_x[exp_order], exp_uptake[exp_mask][exp_order], label='HX-MS Experiment')
        ax.plot(exp_x[exp_order], exp_theory[exp_mask][exp_order], label='HX-MS Theoretical', linestyle='dashed', color='black')
        ax.plot(sim_x[sim_order], sim_uptake[sim_mask][sim_order], label='Upside Simulation')
        ax.plot(sim_x[sim_order], sim_theory[sim_mask][sim_order], label='Upside Theoretical', linestyle='dashed', color='grey')
        ax.set_xscale('log')
        ax.set_ylim(minv, maxv)
        ax.legend()
        ax.set_xlabel('Time (s)')
        ax.set_ylabel('%D Uptake')
        ax.set_title('{}-{} {}'.format(row.pep_starts, row.pep_ends, row.peps))
    
        plt.tight_layout()
        pdf_d.savefig(fig, dpi=300, bbox_inches='tight')
        plt.close()
        plotted_compare = True
    
    pdf_d.close()
    if not plotted_compare:
        print('no peptide comparison plots generated')


def main():
    compare_uptake_curves()
    compare_cooperativity()


if __name__ == "__main__":
    main()
