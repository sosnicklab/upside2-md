#!/bin/bash
# Download the structures of protein_list.tsv (README.md): each PDB entry as mmCIF and, where RCSB still has one, in
# legacy PDB format; each AlphaFold entry's model v6 in PDB format. A file already present is skipped, so a rerun
# fetches only what is missing; OUT_DIR/missing.txt lists the HTTP code and URL of every file not fetched.
#
#     bash fetch_structures.sh LIST OUT_DIR
set -euo pipefail
[ $# -eq 2 ] || { sed -n '2,6p' "$0" >&2; exit 1; }
LIST=$1
OUT=$2
UA=upside-trainset-fetch/1.0    # AlphaFold DB answers curl's default user agent with 403

fetch() {
    [ -s "$2" ] && return
    code=$(curl -s -L -A "$UA" --retry 5 --retry-delay 10 --max-time 120 -o "$2.part" -w '%{http_code}' "$1") || true
    if [ "$code" = 200 ]; then
        mv "$2.part" "$2"
    else
        rm -f "$2.part"
        echo "$code $1" >> "$OUT/missing.txt"
    fi
}

mkdir -p "$OUT/pdb" "$OUT/afdb"
rm -f "$OUT/missing.txt"
for p in $(awk -F'\t' 'NR > 1 && $2 == "PDB" {print substr($1, 1, 4)}' "$LIST" | sort -u); do
    fetch "https://files.rcsb.org/download/$p.cif.gz" "$OUT/pdb/$p.cif.gz"
    fetch "https://files.rcsb.org/download/$p.pdb.gz" "$OUT/pdb/$p.pdb.gz"
done
echo "$(date '+%F %T') PDB done: $(ls "$OUT/pdb" | grep -c cif.gz) mmCIF, $(ls "$OUT/pdb" | grep -c pdb.gz) PDB format"
for a in $(awk -F'\t' 'NR > 1 && $2 == "AFDB" {print $1}' "$LIST"); do
    fetch "https://alphafold.ebi.ac.uk/files/$a-model_v6.pdb" "$OUT/afdb/$a-model_v6.pdb"
done
echo "$(date '+%F %T') AlphaFold done: $(ls "$OUT/afdb" | grep -c pdb) models"
(cd "$OUT" && find pdb afdb -type f | sort | xargs md5sum > MD5SUMS)
echo "$(date '+%F %T') missing: $(cat "$OUT/missing.txt" 2>/dev/null | wc -l) files (missing.txt)"
