#!/usr/bin/env python

import csv, math, os
from collections import OrderedDict
from math import ceil

import numpy as np
import scipy as sp
import pandas as pd
import matplotlib
if 'MPLBACKEND' not in os.environ:
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf as pdf
from matplotlib.font_manager import FontProperties

from helpers import hxfunctions_clean as hxf

sans_serif_fonts = ['Arial', 'DejaVu Sans', 'Liberation Sans', 'Helvetica']


pdb_id = os.environ.get('pdb_id', 'glpG-RKRK-79HIS')  # checkme
sim_id = os.environ.get('sim_id', 'memb_test')  # checkme
hxms_subworkflow = os.environ.get('HXMS_SUBWORKFLOW', 'all').strip().lower()  # checkme

# experimental condition for kchem (beta_chem, dG_eff); pD_corr = pD_read + 0.4, shared with 4.calc_D_uptake.py
pD_corr = float(os.environ.get('pD_corr', '6.70'))  # checkme
exp_temperature_K = float(os.environ.get('exp_temperature_K', '296.15'))  # checkme
# max-D reference: all_d_state's point after HXMS_TCUT is the all-D control; points at HXMS_TMIN < t < HXMS_TCUT
# are fitted; HXMS_TMIN > 0 subtracts all_d_state's uptake at 0 < t <= HXMS_TMIN as forward exchange
all_d_state = os.environ.get('HXMS_ALLD_STATE', 'pd9')  # checkme
t_cut = float(os.environ.get('HXMS_TCUT', '1.5e6'))  # checkme
t_min = float(os.environ.get('HXMS_TMIN', '0'))  # checkme

work_dir = './'
input_dir = '{}/inputs'.format(work_dir)
output_dir = '{}/outputs'.format(work_dir)
result_dir = '{}/results'.format(work_dir)
run_dir = '{}/{}'.format(output_dir, sim_id)
fig_dir = '{}/{}'.format(output_dir, sim_id)
pdb_dir = '{}/pdb'.format(work_dir)

os.makedirs(fig_dir, exist_ok=True)


def load_uptake_dataframe():
    uptake_path = '{}/{}_rawuptake_HXMS.csv'.format(pdb_dir, pdb_id)
    return pd.read_csv(uptake_path)


def load_sequence():
    with open('{}/{}.fasta'.format(input_dir, pdb_id)) as handle:
        return ''.join(line.strip() for line in handle if not line.startswith('>'))


def build_state_frames(uptake_df):
    protein_states = np.array(np.unique(uptake_df['Protein State'].astype('str')))
    state_frames = []
    for protein_state in protein_states:
        state_df = uptake_df.loc[uptake_df['Protein State'] == protein_state].copy()
        for column in ['Deut Time (sec)', '%D', 'Theor Uptake #D', 'maxD', 'Start', 'End']:
            state_df[column] = pd.to_numeric(state_df[column], errors='coerce')
        state_frames.append(state_df)
    return protein_states, state_frames


def build_peptide_metadata(reference_df):
    peptides = list(OrderedDict.fromkeys(reference_df['Sequence'].tolist()))
    peptides_plot = np.array(peptides)

    pep_starts = []
    pep_ends = []
    pep_nums = []
    for peptide in peptides:
        pep_start = reference_df.loc[reference_df['Sequence'] == peptide]['Start'].tolist()[0]
        pep_end = reference_df.loc[reference_df['Sequence'] == peptide]['End'].tolist()[0]
        pep_starts.append(pep_start)
        pep_ends.append(pep_end)
        pep_nums.append(str(pep_start) + '--' + str(pep_end))

    return peptides, peptides_plot, np.array(pep_starts), np.array(pep_ends), pep_nums


def export_peptide_ids(pep_starts, pep_ends, peptides_plot):
    with open('{}/{}/{}_pep_ids.csv'.format(output_dir, sim_id, pdb_id), 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(pep_starts)
        writer.writerow(pep_ends)
        writer.writerow(peptides_plot)


def build_timepoints(state_frames):
    raw_times = []
    for df in state_frames:
        state_times = pd.to_numeric(df['Deut Time (sec)'], errors='coerce').dropna().tolist()
        raw_times.extend(state_times)

    if not raw_times:
        return np.array([])

    return np.array(sorted(np.unique(raw_times)))


def build_uptake_arrays(state_frames, peptides, timepoints):
    df_arrays = []
    df_kchems = []
    df_maxs = []

    for df in state_frames:
        df_array = np.full((len(peptides), len(timepoints)), np.nan)
        df_kchem = np.full((len(peptides), len(timepoints)), np.nan)
        df_max = np.full((len(peptides), len(timepoints)), np.nan)

        for p, peptide in enumerate(peptides):
            curr_df = df.loc[df['Sequence'] == peptide]
            for t, time in enumerate(timepoints):
                time_data = curr_df.loc[curr_df['Deut Time (sec)'] == time]
                if len(time_data) == 0 or pd.isna(time_data['%D'].iloc[0]):
                    continue

                df_array[p][t] = float(time_data['%D'].iloc[0])
                df_kchem[p][t] = float(time_data['Theor Uptake #D'].iloc[0]) / float(time_data['maxD'].iloc[0]) * 100
                df_max[p][t] = float(time_data['maxD'].iloc[0])

        df_arrays.append(df_array)
        df_kchems.append(df_kchem)
        df_maxs.append(df_max)

    return df_arrays, df_kchems, df_maxs


def build_peptide_indexes(pep_nums):
    pep_list = pep_nums
    pep_ind = np.zeros(len(pep_list))
    for p, peptide in enumerate(pep_list):
        pep_ind[p] = pep_list.index(peptide)
    return pep_list, pep_ind.astype(int)


def safe_normalize(perD, ref_value, maxD):
    with np.errstate(divide='ignore', invalid='ignore'):
        perDnorm = (perD - ref_value) / (maxD - ref_value) * 100
    perDnorm[~np.isfinite(perDnorm)] = np.nan
    return perDnorm


def run_normalized_workflow(state_names, peptides_plot, pep_ind, pep_list, timepoints, df_arrays, df_kchems):
    time_s = 1
    plot_time_s = 2
    plot_time_e = -1
    tp = np.array(timepoints)

    allnorms = []
    df_backexs = []
    for df_array in df_arrays:
        state_backex = np.nanmax(df_array[pep_ind], axis=1)
        for d in range(len(state_backex)):
            state_max = np.nanmax(df_array[pep_ind], axis=1)[d]
            if state_backex[d] < state_max:
                state_backex[d] = state_max
        df_backexs.append(state_backex)

        allnorm = []
        for p in pep_ind:
            perD = df_array[p]
            maxD = state_backex[p]

            if math.isnan(perD[time_s]):
                new = np.nanmin(perD[time_s:])
                perDnorm = safe_normalize(perD, new, maxD)
            else:
                perDnorm = safe_normalize(perD, perD[time_s], maxD)
            allnorm.append(perDnorm)

        allnorms.append(np.array(allnorm))

    n = 4
    m = -(-len(pep_ind) // n)
    maxv = 110
    minv = -5
    reference_kchem = df_kchems[0]

    pdf_d_norm = pdf.PdfPages(fig_dir + '/{}_D_norm_uptake_HXMS.pdf'.format(pdb_id))
    for state_name, df_array, allnorm in zip(state_names, df_arrays, allnorms):
        fig = plt.figure(figsize=(4 * n, 3 * m), facecolor='w')
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = sans_serif_fonts

        for p in pep_ind:
            masks = ~np.isnan(allnorm[p][plot_time_s:plot_time_e])
            kchem = reference_kchem[p]

            ax = plt.subplot(int(ceil(len(pep_ind) / n)), n, p + 1)
            ax.plot(np.log10(tp[plot_time_s:plot_time_e]), kchem[plot_time_s:plot_time_e], linestyle='dashed', color='grey', label='Theoretical')
            ax.plot(np.log10(tp[plot_time_s:plot_time_e][masks]), allnorm[p][plot_time_s:plot_time_e][masks], '-o', color='black', alpha=0.8, label='{}'.format(state_name))
            ax.plot(6, allnorm[p][plot_time_e], 'o', color='black', alpha=0.8)

            ax.set_xscale('log')
            ax.set_ylim([minv, maxv])
            plt.title(str(pep_list[p] + ' ' + peptides_plot[pep_ind[p]]))

        fig.text(0.5, 1, '%D Uptake for {}'.format(state_name), fontsize=16, ha='center', va='center')
        fig.text(0.0, 0.5, 'Log Time (s)', fontsize=16, ha='center', va='center', rotation='vertical')
        fig.text(0.5, 0, 'Normalized %D', fontsize=16, ha='center', va='center')
        plt.tight_layout()
        pdf_d_norm.savefig(fig, dpi=300, bbox_inches='tight')
        plt.close()

    pdf_d_norm.close()

    for state_name, allnorm in zip(state_names, allnorms):
        np.save('{}/{}/{}_D_norm_uptake_peps_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), [peptides_plot[pep_ind[p]] for p in pep_ind])
        np.save('{}/{}/{}_D_norm_uptake_time_peps_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), [np.log10(tp[plot_time_s:plot_time_e]) for p in pep_ind])
        np.save('{}/{}/{}_D_norm_uptake_d_norm_peps_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), [allnorm[p][plot_time_s:plot_time_e] for p in pep_ind])
        np.save('{}/{}/{}_D_norm_uptake_d_norm_theor_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), [reference_kchem[p][plot_time_s:plot_time_e] for p in pep_ind])


def run_stretched_exp_workflow(uptake_df, peptides_plot, pep_starts, pep_ends, sequence):
    """Fit every peptide of every state with the lab's procedure (helpers.hxfunctions_clean.fit_peptide)."""
    df = uptake_df.copy()
    df['Protein State'] = df['Protein State'].astype('str')
    for column in ['Deut Time (sec)', '%D', 'Start', 'End']:
        df[column] = pd.to_numeric(df[column], errors='coerce')
    df = df.dropna(subset=['Deut Time (sec)'])
    if all_d_state not in set(df['Protein State']):
        raise SystemExit('HXMS_ALLD_STATE=%s is not a protein state (%s)' % (all_d_state, sorted(set(df['Protein State']))))
    d_max = hxf.max_d_reference(df, all_d_state, t_min, t_cut)
    d_fwd = hxf.forward_d(df, all_d_state, t_min)
    kchem = hxf.getkchem(sequence, pD_corr, exp_temperature_K)

    records = []
    points = []
    for (state, start, end, peptide), rows in df.dropna(subset=['%D']).groupby(['Protein State', 'Start', 'End', 'Sequence']):
        start, end = int(start), int(end)
        if sequence[start - 1:end] != peptide:
            raise SystemExit('peptide %s at %d-%d does not match %s/%s.fasta' % (peptide, start, end, input_dir, pdb_id))
        rec, pts = hxf.fit_peptide(rows['Deut Time (sec)'].to_numpy(float), rows['%D'].to_numpy(float),
                                   d_max.get((start, end), np.nan), d_fwd.get((start, end), 0.0),
                                   hxf.peptide_kchem(kchem, start, end), exp_temperature_K, t_min, t_cut)
        records.append(dict(state=state, start=start, end=end, sequence=peptide, **rec))
        points.append(pts.assign(state=state, start=start, end=end, sequence=peptide))

    coop = pd.DataFrame(records).assign(pD_corr=pD_corr, temperature_K=exp_temperature_K, t_min_s=t_min, t_cut_s=t_cut)
    coop.to_csv('{}/{}_cooperativity.csv'.format(fig_dir, pdb_id), index=False)
    points = pd.concat(points, ignore_index=True)[['state', 'start', 'end', 'sequence', 'time_s', 'D', 'D_norm', 'fit']]
    points.to_csv('{}/{}_cooperativity_points.csv'.format(fig_dir, pdb_id), index=False)
    for state, group in coop.groupby('state'):
        print('%s: %d peptides, %d fitted, %d kept' % (state, len(group), group['fitted'].sum(), group['kept'].sum()))

    points = points[points['fit']]
    times = points['time_s']
    log_t = np.linspace(np.log10(times.min()), np.log10(times.max()), 200)
    n = 4
    m = -(-len(peptides_plot) // n)
    pdf_stretch_exp = pdf.PdfPages(fig_dir + '/{}_stretch_exp_HXMS.pdf'.format(pdb_id))
    for state_name in coop['state'].unique():
        state = coop[coop['state'] == state_name].set_index(['start', 'end'])
        state_points = points[points['state'] == state_name]
        fit_d = np.full((len(peptides_plot), log_t.size), np.nan)
        fit_th = np.full((len(peptides_plot), log_t.size), np.nan)
        fig = plt.figure(figsize=(4 * n, 3 * m), facecolor='w')
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = sans_serif_fonts

        for p, (start, end, peptide) in enumerate(zip(pep_starts, pep_ends, peptides_plot)):
            ax = plt.subplot(m, n, p + 1)
            title = '%d--%d %s' % (start, end, peptide)
            if (start, end) in state.index:
                row = state.loc[(start, end)]
                pts = state_points[(state_points['start'] == start) & (state_points['end'] == end)]
                if row['fitted']:
                    fit_d[p] = 100 * hxf.mystretchsig(log_t, -row['log10_kstr'], row['beta_exp'])
                    fit_th[p] = 100 * hxf.mystretchsig(log_t, -row['log10_kchem_str'], row['beta_chem'])
                    ax.plot(10 ** log_t, fit_d[p], color='black' if row['kept'] else 'gray')
                    ax.plot(10 ** log_t, fit_th[p], linestyle='dashed', color='gray')
                    title += '\n$\\beta_{rel}$ = %.2f $\\pm$ %.2f%s' % (row['beta_rel'], row['beta_rel_err'], '' if row['kept'] else ' (filtered)')
                ax.plot(pts['time_s'], pts['D_norm'], 'o', color='black' if row['kept'] else 'gray')
            ax.set_xscale('log')
            ax.set_xlim(10 ** log_t[0] / 2, 10 ** log_t[-1] * 2)
            ax.set_ylim([-5, 130])
            plt.title(title)

        fig.text(0.5, 1, 'Normalized %D Uptake for {}'.format(state_name), fontsize=16, ha='center', va='center')
        fig.text(0.0, 0.5, 'Normalized %D', fontsize=16, ha='center', va='center', rotation='vertical')
        fig.text(0.5, 0, 'Time (s)', fontsize=16, ha='center', va='center')
        plt.tight_layout()
        pdf_stretch_exp.savefig(fig, dpi=300, bbox_inches='tight')
        plt.close()

        np.save('{}/{}/{}_stretch_exp_peps_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), list(peptides_plot))
        np.save('{}/{}/{}_stretch_exp_time_peps_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), log_t)
        np.save('{}/{}/{}_stretch_exp_d_norm_peps_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), fit_d)
        np.save('{}/{}/{}_stretch_exp_d_norm_theor_{}.npy'.format(output_dir, sim_id, pdb_id, state_name), fit_th)

    pdf_stretch_exp.close()


def main():
    uptake_df = load_uptake_dataframe()
    state_names, state_frames = build_state_frames(uptake_df)
    peptides, peptides_plot, pep_starts, pep_ends, pep_nums = build_peptide_metadata(state_frames[0])
    timepoints = build_timepoints(state_frames)

    export_peptide_ids(pep_starts, pep_ends, peptides_plot)

    df_arrays, df_kchems, df_maxs = build_uptake_arrays(state_frames, peptides, timepoints)
    pep_list, pep_ind = build_peptide_indexes(pep_nums)

    if hxms_subworkflow not in {'all', 'normalized', 'stretched'}:
        raise SystemExit('unsupported HXMS_SUBWORKFLOW: %s' % hxms_subworkflow)

    if hxms_subworkflow in {'all', 'normalized'}:
        run_normalized_workflow(state_names, peptides_plot, pep_ind, pep_list, timepoints, df_arrays, df_kchems)

    if hxms_subworkflow in {'all', 'stretched'}:
        run_stretched_exp_workflow(uptake_df, peptides_plot, pep_starts.astype(int), pep_ends.astype(int), load_sequence())


if __name__ == '__main__':
    main()
