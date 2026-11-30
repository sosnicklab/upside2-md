"""Per-chain table of the PISCES chains from the RCSB metadata (no coordinates).

Usage: python pdb_table.py <pisces_list> <pdb_meta.jsonl> <out.tsv>
"""
import json
import sys

import pandas as pd

# Crystallisation and buffer additives; any other non-polymer entity is reported as a ligand.
MEMBRANE = {'OPM', 'PDBTM', 'MemProtMD', 'mpstruc'}
ADDITIVES = set('''HOH SO4 PO4 GOL EDO PEG PGE PG4 1PE P6G MPD ACT ACY FMT CL NA K BR IOD NO3 TRS
EPE MES BME DMS IPA EOH MOH CIT FLC TAR MLI SCN NH4 IMD BU3 PEG12 2PE 15P 12P PE4 PE8 XPE CXS AZI DIO
'''.split())


def chain_rows(entry, wanted_chains):
    info = entry['rcsb_entry_info']
    asm1 = [a for a in entry['assemblies'] or []
            if a['rcsb_assembly_container_identifiers']['assembly_id'] == '1']
    sym = asm1[0]['rcsb_struct_symmetry'] if asm1 and asm1[0]['rcsb_struct_symmetry'] else []
    glob = [s for s in sym if s['kind'] == 'Global Symmetry']
    olig = glob[0]['oligomeric_state'] if glob else ''
    stoich = ' '.join(glob[0]['stoichiometry']) if glob else ''
    ligands = sorted({n['nonpolymer_comp']['chem_comp']['id'] for n in entry['nonpolymer_entities'] or []})
    for ent in entry['polymer_entities']:
        ids = ent['rcsb_polymer_entity_container_identifiers']
        poly = ent['entity_poly']
        org = ent['rcsb_entity_source_organism'] or [{}]
        membrane = sorted({a['type'] for a in ent['rcsb_polymer_entity_annotation'] or []} & MEMBRANE)
        for inst in ent['polymer_entity_instances']:
            cid = inst['rcsb_polymer_entity_instance_container_identifiers']
            if cid['auth_asym_id'] not in wanted_chains:
                continue
            ann = inst['rcsb_polymer_instance_annotation'] or []
            cath = sorted({a['annotation_id'] for a in ann if a['type'] == 'CATH'})
            ecod = sorted({a['annotation_id'] for a in ann if a['type'] == 'ECOD'})
            feat = {f['type']: f for f in inst['rcsb_polymer_instance_feature_summary'] or []}
            unobs = feat.get('UNOBSERVED_RESIDUE_XYZ', {}).get('coverage') or 0.0
            yield dict(
                chain=entry['rcsb_id'] + cid['auth_asym_id'],
                deposit=entry['rcsb_accession_info']['deposit_date'][:10],
                n_protein_entities=info['polymer_entity_count_protein'],
                n_na_entities=info['polymer_entity_count_nucleic_acid'],
                oligomeric_state=olig, stoichiometry=stoich,
                ligands=' '.join(l for l in ligands if l not in ADDITIVES),
                uniprot=' '.join(ids['uniprot_ids'] or []),
                organism=org[0].get('ncbi_scientific_name', ''),
                taxid=org[0].get('ncbi_taxonomy_id', ''),
                seq_len=poly['rcsb_sample_sequence_length'],
                nonstd=' '.join(poly['rcsb_non_std_monomers'] or []),
                n_disulfide=info['disulfide_bond_count'] or 0,
                membrane=' '.join(membrane),
                n_obs=round(poly['rcsb_sample_sequence_length'] * (1 - unobs)),
                n_cath=len(cath), cath=' '.join(cath),
                n_ecod=len(ecod),
                seq=poly['pdbx_seq_one_letter_code_can'].replace('\n', ''))


def main(pisces, meta, out):
    pis = pd.read_csv(pisces, sep=r'\s+')
    pis['entry'] = pis.PDBchain.str[:4]
    pis['auth'] = pis.PDBchain.str[4:]
    want = pis.groupby('entry').auth.apply(set).to_dict()
    rows = []
    for line in open(meta):
        e = json.loads(line)
        if e['rcsb_id'] in want:
            rows.extend(chain_rows(e, want[e['rcsb_id']]))
    tab = pd.DataFrame(rows)
    tab = pis.rename(columns={'PDBchain': 'chain'})[['chain', 'len', 'resol', 'rfac']].merge(tab, on='chain', how='left')
    print('%d PISCES chains, %d matched to metadata' % (len(pis), tab.deposit.notna().sum()))
    tab.to_csv(out, sep='\t', index=False)


if __name__ == '__main__':
    main(*sys.argv[1:4])
