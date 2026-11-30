"""Fetch RCSB metadata (no coordinates) for a list of PDB entries.

Usage: python fetch_pdb_meta.py <entry_id_file> <out.jsonl>
Each line of the input is a 4-character entry id; each output line is the raw GraphQL record of one entry.
Entries already present in <out.jsonl> are skipped, so an interrupted run resumes.
"""
import json
import os
import sys
import time

import requests

URL = 'https://data.rcsb.org/graphql'
BATCH = 100
QUERY = '''query($ids: [String!]!) { entries(entry_ids: $ids) {
  rcsb_id
  rcsb_entry_info { resolution_combined polymer_entity_count_protein polymer_entity_count_nucleic_acid
                    nonpolymer_entity_count deposited_polymer_monomer_count disulfide_bond_count }
  rcsb_accession_info { deposit_date }
  exptl { method }
  assemblies { rcsb_assembly_container_identifiers { assembly_id }
               rcsb_struct_symmetry { kind oligomeric_state stoichiometry } }
  nonpolymer_entities { nonpolymer_comp { chem_comp { id } } }
  polymer_entities {
    rcsb_polymer_entity_container_identifiers { entity_id uniprot_ids }
    rcsb_entity_source_organism { ncbi_scientific_name ncbi_taxonomy_id }
    entity_poly { rcsb_entity_polymer_type rcsb_sample_sequence_length rcsb_non_std_monomer_count rcsb_non_std_monomers
                  pdbx_seq_one_letter_code_can }
    rcsb_polymer_entity_annotation { type annotation_id }
    polymer_entity_instances {
      rcsb_polymer_entity_instance_container_identifiers { asym_id auth_asym_id }
      rcsb_polymer_instance_annotation { type annotation_id }
      rcsb_polymer_instance_feature_summary { type count coverage } } } } }'''


def fetch(ids):
    for attempt in range(5):
        try:
            r = requests.post(URL, json={'query': QUERY, 'variables': {'ids': ids}}, timeout=120)
            r.raise_for_status()
            return r.json()['data']['entries']
        except (requests.RequestException, KeyError, ValueError) as e:
            print('batch %s... failed (%s), retry %d' % (ids[0], e, attempt + 1), flush=True)
            time.sleep(10 * (attempt + 1))
    raise RuntimeError('batch starting %s failed 5 times' % ids[0])


def main(id_file, out):
    ids = sorted({l.strip().upper() for l in open(id_file) if l.strip()})
    done = set()
    if os.path.exists(out):
        done = {json.loads(l)['rcsb_id'] for l in open(out)}
    todo = [i for i in ids if i not in done]
    print('%d entries, %d done, %d to fetch' % (len(ids), len(done), len(todo)), flush=True)
    with open(out, 'a') as f:
        for k in range(0, len(todo), BATCH):
            for e in fetch(todo[k:k + BATCH]):
                if e is not None:
                    f.write(json.dumps(e) + '\n')
            f.flush()
            print('%d / %d' % (min(k + BATCH, len(todo)), len(todo)), flush=True)
            time.sleep(0.5)


if __name__ == '__main__':
    main(*sys.argv[1:3])
