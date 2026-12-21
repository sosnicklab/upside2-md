# The expanded training set: PDB chains plus AlphaFold structures

A list of proteins only; no coordinates are kept or were downloaded. The AlphaFold filter read AlphaFold DB's
per-residue pLDDT and PAE files, which hold scores, not structures. Built 2026-11-29, membrane proteins removed 2026-11-30
(plan.md Phase 45, findings 1.50).

| split | size | PDB | AlphaFold | AlphaFold share |
|---|---|---|---|---|
| train | small (50-150) | 492 | 1,227 | 71% |
| train | large (151-500) | 802 | 1,625 | 67% |
| val | small / large | 78 / 110 | | |
| test | small / large | 74 / 113 | | |
| all | | 1,669 | 2,852 | 69% of training |

Small proteins train whole, as the 456 do. Large ones train as crops of 100 residues in a frozen native context
(`upside3.md` 8.3.5 L5; `pdb_list`) and are tested whole. Val and test are experimental structures only.

## Files

| file | what it is |
|---|---|
| `protein_list.tsv` | one row per protein, the columns below |
| `heldout_topologies.txt` | the 213 CATH topologies held out from training (val and test) |
| `test_ids/` | PDB ids of the current test proteins, screened out of training: the 44-domain panel, the mdCATH candidates, Jumper 2018's benchmark and 1ENH, 2LZM, 2RN2, 1YOB (`ids_bench.txt`) |
| `build/` | the scripts that built the list; thresholds in `build/config.py` |
| `fetch_structures.sh` | downloads the listed structures (Structures below) |
| `check_structures.py` | checks each downloaded structure against its row |
| `pdb_list` | the trainer's list of the training split, by `write_pdb_list.py` from `build_inputs.py`'s `build.tsv` and `coordinate_checks.tsv` (2026-12-21): 3,287 proteins, 1,183 whole (`-`) and 2,104 crops (`start-end`, at a position seeded by the code) |
| `minibatches` | the deal, by `write_pdb_list.py`: 25 minibatches of 131 or 132 in a seeded order, the pools as they are (68% AlphaFold) |
| `coordinate_checks.tsv` | `coordinate_checks.py`'s table, a row per written protein: Rg, exposed hydrophobic fraction, best TM-score to val or test, the flags, `drop` |
| `write_pdb_list.py` | writes `pdb_list` and `minibatches` (the deal, about 129 a minibatch) from `build.tsv` and the checks' table: a protein over 150 residues trains as a crop of 100 |
| `coordinate_checks.py` | the checks that need coordinates (below) |
| `build_inputs.py` | the trainer's inputs from the downloaded structures, one directory per split; a `*` in a FASTA marks the native's cis peptide bond before that residue, held cis by the omega spring (plan.md Phase 59) |

`protein_list.tsv` columns:
- `id`: PDB chain (`1ABCA`) or AlphaFold DB entry (`AF-<UniProt>-F1`, model v6);
- `source`, `split`, `size`;
- `rank`: the order inside each (split, size, source), so a budget takes ranks 1 to N. PDB ranks are a seeded
  permutation; AlphaFold ranks follow the seeded cluster order;
- `n_res`, `region`: for AlphaFold, the kept residues in UniProt numbering after the low-pLDDT termini are trimmed;
  for PDB, the observed residues of the chain;
- `resolution` (PDB); `plddt_mean`, `plddt_min`, `pae_mean`, `pae_domain_pair_max` (AlphaFold, over the kept region);
- `cath`, `cath_class`: CATH labels from RCSB for PDB, from TED for AlphaFold (`-` is a TED domain with no CATH label);
- `fold_checked`: the chain's CATH topologies were checked against the held-out ones. False for a PDB chain without a
  CATH label, and for an AlphaFold entry with no TED domain inside the kept region or one without a CATH topology;
- `uniprot`, `organism`, `in_old456` (the chain's entry is one of the 456), `seq` (SEQRES for PDB, the kept region
  for AlphaFold).

## Rules

**PDB.** Jumper 2018's selection applied to today's PDB:
- the PISCES list of 2026-11-11: under 30% identity, X-ray, 2.2 A or better, R 0.25 or less, no chain breaks;
- from RCSB metadata:
  - monomeric in assembly 1, one protein entity, no nucleic acid;
  - no ligand beyond crystallisation additives;
  - no membrane annotation (OPM, PDBTM, MemProtMD, mpstruc);
  - no disulfide, since Upside has no disulfide term;
  - no non-standard residue except MSE;
  - 50-500 observed residues.

Of the 11,928 PISCES chains, 1,864 pass. The rest fail on oligomer state (6,779), ligand (2,658), disulfide (443),
non-standard residue (78), size (63) or membrane (43).

Membrane check, 2026-11-30. A detergent is a ligand, so a chain crystallized in detergent fails above. TMbed on every
chain's SEQRES puts a transmembrane residue among the observed residues of 6 chains. Three are proteins that insert
into membranes, crystallized here in their water-soluble form: BAX with its C-terminal helix in its own groove
(5W60A, val), and two pore-forming toxins, Hemolysin BL L1 (7NMQA, test) and a Bt crystal protein (2D42A, test).
The three in training are a construct terminus (RetS periplasmic domain 3JYBA, 5 residues; NqrC soluble domain
3LWXA, 7) and two short segments of the secreted effector SIX8 (8EB9A). All stay.

**Split.**
- Whole CATH topologies are held out, about 10% of chains to val and 10% to test, so val and test are new folds.
  Topologies holding more than 2% of the chains stay in training.
- A chain within 30% identity of one of the 456 is never held out, since every ff3.x run starts from ff2.1; in a
  held-out topology it is dropped (76).
- A training chain within 30% identity of a current test protein is dropped (19).
- A chain spanning a held-out and a training topology is dropped (100).

**AlphaFold, training only.** The target was AF2's 75% (SI 1.2.4: three AlphaFold proteins per PDB training chain, per
size class). Every candidate cluster was tried, and 69% is what passes.
- Candidates: Swiss-Prot entries of 50-600 residues with an AlphaFold model, no PDB entry and no fragment flag (443,586
  on 2026-11-29).
- Annotation filter (`af_annotation_filter.py`), which leaves 154,561:
  - no membrane segment, disulfide or propeptide;
  - no cofactor annotation, and no keyword for a bound metal, iron-sulfur cluster, heme, flavin, nicotinamide or
    other cofactor (AlphaFold builds the bound fold without it);
  - no annotated oligomer or complex;
  - one mature chain, the 20 standard residues only, no residue type above 80% of the sequence.
- Clustered at 30% identity and 0.5 coverage with mmseqs2, giving 21,157 clusters. Each cluster is tried in a seeded
  order, up to three members, and keeps the first that passes.
- Leakage: a member within 30% identity of a val, test or current test protein is not tried (8,023 dropped). No TED
  domain may lie in a held-out topology.
- Confidence filter (`af_confidence.py`), per Jumper's pLDDT and PAE emphasis:
  - within the mature chain, termini below pLDDT 70 are trimmed;
  - every kept residue is at or above 70, and the kept mean at or above 90;
  - the mean PAE over the kept region is at most 5 A, and so is the mean PAE between every pair of its TED domains;
  - the model's sequence must equal UniProt's.

32,296 members were tried. They failed on an internal residue below pLDDT 70 (18,543), kept length outside 50-500
(4,413), no model in AFDB v6 (2,366), a held-out topology (1,659), mean PAE (1,422), mean pLDDT (523), domain-pair PAE
(416), the model's sequence against UniProt's (44) or TED's domain sequences against the model (18). 2,892 passed.
- Membrane filter (`af_tmbed.py`). UniProt marks no transmembrane segment on many low-annotation Swiss-Prot entries,
  so the annotation filter let membrane proteins through: outer-membrane porins and other beta barrels, and helical
  membrane enzymes such as a beta-carotene hydroxylase. TMbed (Bernhofer & Rost 2022) predicts transmembrane helices
  and beta strands from the sequence; its labels come from the authors' Swiss-Prot predictions of 2022-05-11 (2,793
  entries, sequence unchanged) and from a local run for the other 99. An entry is dropped if any kept residue is
  labelled transmembrane: 40, of which 11 have beta strands (9 barrels) and 29 only helices. Three of the 40 are
  soluble domains whose kept region clips 1-7 residues of an anchor helix outside it; the rule keeps it simple and
  loses those three. A cluster that loses its entry is not tried again, which costs at most 40 replacements. The
  remaining entries are ranked again.

2,852 remain. Of these, 190 lie within 30% identity of a PDB training chain. Lipid-anchored and peripheral membrane
proteins stay (83 lipid-anchored and 43 peripheral by UniProt): their chain is a soluble fold.

## Coordinate checks (`coordinate_checks.py`, run 2026-12-21; repo findings 1.54)

Over the 4,499 written proteins (rules in `coordinate_checks.py`):
- Rg less compact than any of Jumper's 456 on their line (Rg = 2.112 N^0.391, the least compact 11.8% above): 673
  training proteins, 386 of them small AlphaFold models; 21 val, 33 test.
- Exposed hydrophobic fraction above median + 3 MAD (0.373): 48 training proteins, none in val or test.
- Fold leakage: best TM-score to a val or test protein above the 99th percentile (0.767) of the training proteins whose
  CATH topologies were checked: 204 of the 1,841 unchecked.

The first forms of the Rg and fold rules, scikit-learn's default RANSAC threshold and TM 0.5, failed their controls
(19% of Jumper's 456 flagged; 93% of the CATH-checked training proteins flagged) and were replaced by these, calibrated
on the same controls (user 12-21; repo findings 1.54). The 841 flagged training proteins are left out of `pdb_list`,
which keeps 3,287; val and test are unchanged and their flags recorded in the table.

## Rebuild

The scripts read and write a work directory holding `lists/` (downloads), `work/` (mmseqs) and `out/`. They need
pandas, numpy and requests, and mmseqs2 on `PATH` (version 20-ae60e here). The membrane step also needs TMbed 1.0.2
in its own environment (`pip install torch "transformers<4.50" sentencepiece typer h5py tqdm
git+https://github.com/BernhoferM/TMbed.git`; transformers 5 cannot load ProtT5's tokenizer), which downloads the
2.25 GB ProtT5-XL encoder on first use. From `WORK/scripts`, a copy of `build/`:

```bash
# downloads into lists/
P=https://dunbrack.fccc.edu/pisces/download
F=cullpdb_pc30.0_res0.0-2.2_noBrks_len40-10000_R0.25_Xray_d2026_11_11_chains11928
curl -s -L -o ../lists/$F $P/$F
tail -n +2 <repo>/training/sets/upside456/pdb_list | sort > ../lists/old456.txt
cp <repo>/training/sets/expanded/test_ids/*.txt ../lists/
awk 'NR>1{print substr($1,1,4)}' ../lists/$F | cat - ../lists/old456.txt ../lists/ids_*.txt | tr a-z A-Z | sort -u \
    > ../lists/ids_all.txt
Q='reviewed:true AND length:[50 TO 600] AND database:alphafolddb AND NOT database:pdb AND fragment:false'
C=accession,length,organism_id,organism_name,keywordid,cc_subunit,cc_cofactor,ft_disulfid,ft_transmem,ft_intramem
C=$C,ft_chain,ft_propep,sequence
curl -s -G https://rest.uniprot.org/uniprotkb/stream --data-urlencode "query=$Q" --data-urlencode format=tsv \
    --data-urlencode compressed=true --data-urlencode fields=$C -o ../lists/uniprot_sprot_af_nopdb.tsv.gz
curl -s -L -o ../lists/swissprot_110522_tmbed.preds \
    https://zenodo.org/api/records/14705941/files/swissprot_110522_tmbed.preds/content    # md5 5cc47fc8...

python fetch_pdb_meta.py ../lists/ids_all.txt ../lists/pdb_meta.jsonl          # RCSB GraphQL
python pdb_table.py ../lists/$F ../lists/pdb_meta.jsonl ../lists/pdb_chains.tsv
python pdb_split.py ../lists ../out
python af_annotation_filter.py ../lists/uniprot_sprot_af_nopdb.tsv.gz ../lists/af_annot.tsv ../lists/af_annot.fasta
mmseqs easy-cluster ../lists/af_annot.fasta ../work/af30 ../work/tmp --min-seq-id 0.30 -c 0.5 --cov-mode 0
python af_confidence.py ../lists ../out      # AFDB and TED requests; about 13 h at AFDB's rate limit
python af_tmbed.py ../lists ../out           # stops, listing the 99 entries without TMbed labels
python -m tmbed predict -f ../out/af_tmbed_missing.fasta -p ../lists/af_tmbed_local.pred --no-use-gpu -t 3
python af_tmbed.py ../lists ../out
python assemble.py ../out
```

`af_confidence.py` caches one record per tried member in `out/af_tried.jsonl`, so an interrupted run resumes
without refetching. RCSB, UniProt, AlphaFold DB and TED change over time, so a rebuild on a later date gives a
different list; this one is the record.

Checked 2026-11-29: these scripts, run in a fresh directory on the same downloads and the confidence cache,
reproduce `protein_list.tsv` byte for byte. mmseqs2 wrote its cluster blocks in a different order, which the scripts
do not read (they sort the representatives); the member order inside each cluster, which the seeded shuffle does read,
was the same. Checked 2026-11-30: the local TMbed run reproduces the published Swiss-Prot labels residue for residue on 12
entries (5 membrane, 7 soluble), and `assemble.py` run twice writes the same file.
