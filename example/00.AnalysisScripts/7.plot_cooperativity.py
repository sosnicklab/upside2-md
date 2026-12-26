#!/usr/bin/env python
"""Cooperativity figures and tables from the stretched-exponential fits written by 0.run_HXMS.py."""

import os

import matplotlib
if 'MPLBACKEND' not in os.environ:
    matplotlib.use('Agg')
import matplotlib.backends.backend_pdf as pdf
import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd
import scienceplots  # noqa: F401, registers the 'science' styles

from helpers import hxfunctions_clean as hxf

pdb_id = os.environ.get('pdb_id', 'glpG-RKRK-79HIS')  # checkme
sim_id = os.environ.get('sim_id', 'memb_test')  # checkme
# added to residue numbers in figures and tables (e.g. 66 maps the GlpG construct onto native numbering)
residue_offset = int(os.environ.get('residue_offset', '0'))  # checkme
# shaded secondary-structure ranges in construct numbering, e.g. "29-47,82-102"
ss_ranges = [tuple(int(v) for v in item.split('-')) for item in os.environ.get('coop_ss_ranges', '').split(',') if item.strip()]  # checkme
# other runs' *_cooperativity.csv to overlay; their times are put on the effective time of this run's pD, T and sequence
extra_runs = [item.strip() for item in os.environ.get('coop_extra_runs', '').split(',') if item.strip()]  # checkme
# peptides for a Table-1 style summary, "start-end" after residue_offset, e.g. "155-170,184-205"
table_peptides = [item.strip() for item in os.environ.get('coop_table_peptides', '').split(',') if item.strip()]  # checkme

work_dir = './'
fig_dir = '{}/results'.format(work_dir)
os.makedirs(fig_dir, exist_ok=True)

STATE_COLORS = ['black', 'red', 'blue', 'green', 'gray']
RESIDUE_MAP_MIN_DG = 2.0  # kcal/mol; peptides below this dG_eff are left out of the residue map
REPORT_COLUMNS = ['beta_rel', 'beta_rel_err', 'beta_exp', 'beta_exp_err', 'beta_chem', 'beta_chem_err', 'dG_eff',
                  'dG_eff_err', 'D_max', 'delta_D_norm', 'D_final_norm']
plt.style.use(['science', 'no-latex', 'nature'])


def load_run(coop_path):
    coop = pd.read_csv(coop_path)
    points = pd.read_csv(coop_path.replace('_cooperativity.csv', '_cooperativity_points.csv'))
    return coop, points[points['fit']]


def load_sequence():
    with open('{}/inputs/{}.fasta'.format(work_dir, pdb_id)) as handle:
        return ''.join(line.strip() for line in handle if not line.startswith('>'))


def plot_profile(coop, pages):
    """beta_rel and dG_eff of each kept peptide drawn over its exchanging residues (start+2..end)."""
    for state, group in coop.groupby('state', sort=False):
        fit = group[group['kept']]
        if fit.empty:
            continue
        x0 = fit['start'] + 2 + residue_offset - 0.5
        x1 = fit['end'] + residue_offset + 0.5
        mid = 0.5 * (x0 + x1)

        fig, (ax_b, ax_g) = plt.subplots(2, 1, sharex=True, figsize=(7.0, 4.5))
        for ax in (ax_b, ax_g):
            for lo, hi in ss_ranges:
                ax.axvspan(lo + residue_offset - 0.5, hi + residue_offset + 0.5, color='gray', alpha=0.15, lw=0)
        for y in (0.8, 0.9, 1.1, 1.2):
            ax_b.axhline(y, color='gray', ls='--', lw=0.5)
        ax_b.axhline(1.0, color='black', ls='--', lw=0.5)
        ax_b.hlines(fit['beta_rel'], x0, x1, color='black', lw=2.5)
        ax_b.vlines(mid, fit['beta_rel'] - fit['beta_rel_err'], fit['beta_rel'] + fit['beta_rel_err'], color='blue', lw=1)
        ax_b.set_ylim(0, max(1.5, (fit['beta_rel'] + fit['beta_rel_err']).max() + 0.05))
        ax_b.set_ylabel(r'$\beta_{rel} = \beta_{exp}/\beta_{chem}$')
        ax_b.set_title('{} {}'.format(pdb_id, state))

        ax_g.hlines(fit['dG_eff'], x0, x1, color='black', lw=2.5)
        ax_g.vlines(mid, fit['dG_eff'] - fit['dG_eff_err'], fit['dG_eff'] + fit['dG_eff_err'], color='blue', lw=1)
        ax_g.set_ylim(0, (fit['dG_eff'] + fit['dG_eff_err']).max() + 1)
        ax_g.set_ylabel(r'$\Delta G_{eff}$ (kcal/mol)')
        ax_g.set_xlabel('Residue')
        fig.tight_layout()
        pages.savefig(fig)
        plt.close(fig)


def residue_table(coop, sequence):
    """Per residue: beta_rel averaged with weights 1/N_HX over the kept peptides with dG_eff >= RESIDUE_MAP_MIN_DG
    (status mapped). Other residues: low_dG (only kept peptides below that dG_eff), filtered (only fitted peptides
    that fail the filters), none (no fitted peptide)."""
    frames = []
    for state, group in coop.groupby('state', sort=False):
        kept = group[group['kept']]
        mapped = kept[kept['dG_eff'] >= RESIDUE_MAP_MIN_DG]
        mean, count = hxf.residue_mean(mapped['start'], mapped['end'], mapped['beta_rel'], len(sequence), 1.0 / mapped['n_hx'])
        _, n_kept = hxf.residue_mean(kept['start'], kept['end'], np.ones(len(kept)), len(sequence))
        failed = group[group['fitted'] & ~group['kept']]
        _, n_failed = hxf.residue_mean(failed['start'], failed['end'], np.ones(len(failed)), len(sequence))
        frames.append(pd.DataFrame({
            'state': state,
            'residue': np.arange(1, len(sequence) + 1),
            'residue_label': np.arange(1, len(sequence) + 1) + residue_offset,
            'aa': list(sequence),
            'beta_rel': mean,
            'n_peptides': count,
            'status': np.select([count > 0, n_kept > 0, n_failed > 0], ['mapped', 'low_dG', 'filtered'], 'none'),
        }))
    return pd.concat(frames, ignore_index=True)


def write_bfactor_pdbs(res_df, sequence):
    """PDB per state with B = beta_rel (mapped), -1 (filtered), -2 (low_dG or none)."""
    path = '{}/pdb/{}.pdb'.format(work_dir, pdb_id)
    if not os.path.isfile(path):
        print('no %s, skipping B-factor PDBs' % path)
        return
    traj = md.load_pdb(path)
    traj = traj.atom_slice(traj.topology.select('protein'))
    if ''.join(residue.code or 'X' for residue in traj.topology.residues) != sequence:
        print('protein residues in %s do not match the FASTA, skipping B-factor PDBs' % path)
        return
    atom_residue = np.array([atom.residue.index for atom in traj.topology.atoms])
    for state, group in res_df.groupby('state', sort=False):
        value = np.select([group['status'] == 'mapped', group['status'] == 'filtered'], [group['beta_rel'], -1.0], -2.0)
        traj.save_pdb('{}/{}_beta_rel_{}.pdb'.format(fig_dir, pdb_id, state.replace(' ', '_')), bfactors=value[atom_residue])


def plot_uptake(sources, pages):
    """One page per peptide (start, end) fitted in any source: normalized %D with the stretched-exp fit and the
    unstructured-peptide fit for kept peptides, raw %D (open) otherwise. Times of extra runs are multiplied by
    the peptide's geometric-mean kchem ratio to the main run (effective time)."""
    colors = {}
    for index, (coop, _, _) in enumerate(sources):
        for state in coop.loc[coop['fitted'], 'state'].unique():
            colors[(index, state)] = STATE_COLORS[len(colors) % len(STATE_COLORS)]

    peptides = pd.concat([coop.loc[coop['fitted'], ['start', 'end']] for coop, _, _ in sources]).drop_duplicates()
    for start, end in peptides.sort_values(['start', 'end']).itertuples(index=False):
        fig, ax = plt.subplots(figsize=(3.3, 2.5))
        t_lo, t_hi = np.inf, 0.0
        for index, (coop, points, log10_kref) in enumerate(sources):
            for row in coop[(coop['start'] == start) & (coop['end'] == end)].itertuples():
                pts = points[(points['state'] == row.state) & (points['start'] == start) & (points['end'] == end)]
                if pts.empty or (index, row.state) not in colors:
                    continue
                factor = 1.0 if log10_kref is None else 10 ** (row.log10_kchem_gmean - log10_kref(start, end))
                color = colors[(index, row.state)]
                t = pts['time_s'].to_numpy() * factor
                t_lo, t_hi = min(t_lo, t.min()), max(t_hi, t.max())
                if not row.kept:
                    ax.plot(t, pts['D'], 'o', color=color, mfc='none', ms=3, label='{} (raw %D, not kept)'.format(row.state))
                    continue
                ax.plot(t, pts['D_norm'], 'o', color=color, ms=3)
                grid = np.geomspace(t.min(), t.max(), 200)
                ax.plot(grid, 100 * hxf.mystretchsig(np.log10(grid / factor), -row.log10_kstr, row.beta_exp), color=color,
                        label=r'{}: $\beta_{{rel}}$ = {:.2f} $\pm$ {:.2f}'.format(row.state, row.beta_rel, row.beta_rel_err))
                s_chem = -row.log10_kchem_str
                chem = np.geomspace(10 ** (s_chem - 2), 10 ** (s_chem + 2), 100)
                ax.plot(chem * factor, 100 * hxf.mystretchsig(np.log10(chem), s_chem, row.beta_chem), color=color, ls='--', lw=0.6)
                t_lo = min(t_lo, chem[0] * factor)
        ax.set_xscale('log')
        ax.set_xlim(t_lo, t_hi * 2)
        ax.set_ylim(-5, 110)
        ax.set_xlabel('Effective time (s)' if len(sources) > 1 else 'Time (s)')
        ax.set_ylabel('Normalized %D')
        ax.set_title('{}-{}'.format(start + residue_offset, end + residue_offset), fontsize=6)
        ax.legend(fontsize=4.5, loc='best')
        fig.tight_layout()
        pages.savefig(fig)
        plt.close(fig)


def write_tables(coop):
    """Report of every kept peptide per state (columns as the lab's report table), and a Table-1 style summary
    of the listed peptides with their 1/N_HX weighted mean and SD of beta_rel."""
    kept = coop[coop['kept']]
    report = kept[['state', 'start', 'end', 'sequence', 'n_hx'] + REPORT_COLUMNS].copy()
    report.insert(1, 'peptide', (report['start'] + residue_offset).astype(str) + '-' + (report['end'] + residue_offset).astype(str))
    report.drop(columns=['start', 'end']).to_csv('{}/{}_coop_report.csv'.format(fig_dir, pdb_id), index=False)
    if not table_peptides:
        return
    keys = [tuple(int(v) - residue_offset for v in item.split('-')) for item in table_peptides]
    rows = []
    for state, group in report.groupby('state', sort=False):
        sel = group[[(start, end) in keys for start, end in zip(group['start'], group['end'])]]
        if sel.empty:
            continue
        rows.extend(sel.drop(columns=['start', 'end']).to_dict('records'))
        weights = 1.0 / sel['n_hx']
        mean = np.sum(weights * sel['beta_rel']) / np.sum(weights)
        sd = np.sqrt(np.sum(weights * (sel['beta_rel'] - mean) ** 2) / np.sum(weights))
        rows.append(dict(state=state, peptide='weighted mean (1/N_HX), weighted SD', beta_rel=mean, beta_rel_err=sd))
        missing = sorted(set(keys) - set(zip(sel['start'], sel['end'])))
        if missing:
            print('%s: peptides not kept or absent: %s' % (state, ['%d-%d' % (s + residue_offset, e + residue_offset) for s, e in missing]))
    pd.DataFrame(rows).astype({'n_hx': 'Int64'}).to_csv('{}/{}_coop_table.csv'.format(fig_dir, pdb_id), index=False)


def main():
    coop, points = load_run('{}/outputs/{}/{}_cooperativity.csv'.format(work_dir, sim_id, pdb_id))
    sim_path = '{}/{}_upside_cooperativity.csv'.format(fig_dir, pdb_id)
    if os.path.isfile(sim_path):
        sim_coop, sim_points = load_run(sim_path)
        coop = pd.concat([coop, sim_coop], ignore_index=True)
        points = pd.concat([points, sim_points], ignore_index=True)
        print('%s: Upside fitted at the experiment\'s time points, pD and T' % sim_path)
    sequence = load_sequence()
    kchem_ref = hxf.getkchem(sequence, coop['pD_corr'].iloc[0], coop['temperature_K'].iloc[0])

    def log10_kref(start, end):
        return np.mean(np.log10(hxf.peptide_kchem(kchem_ref, start, end)))

    sources = [(coop, points, None)]
    for path in extra_runs:
        extra_coop, extra_points = load_run(path)
        print('%s: effective time at pD %.2f, %.2f K' % (path, coop['pD_corr'].iloc[0], coop['temperature_K'].iloc[0]))
        sources.append((extra_coop, extra_points, log10_kref))

    with pdf.PdfPages('{}/{}_coop_profile.pdf'.format(fig_dir, pdb_id)) as pages:
        plot_profile(coop, pages)
    res_df = residue_table(coop, sequence)
    res_df.to_csv('{}/{}_coop_residue.csv'.format(fig_dir, pdb_id), index=False)
    write_bfactor_pdbs(res_df, sequence)
    with pdf.PdfPages('{}/{}_coop_uptake.pdf'.format(fig_dir, pdb_id)) as pages:
        plot_uptake(sources, pages)
    write_tables(coop)


if __name__ == '__main__':
    main()
