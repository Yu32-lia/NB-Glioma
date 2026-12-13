#!/usr/bin/env bash
# LDSC 1.0.1. Both inputs must already exclude the MHC.
set -euo pipefail
[[ $# == 5 ]] || { echo "Usage: $0 NB.tsv glioma.tsv LDSC_DIR REF_DIR OUT_DIR" >&2; exit 2; }
ldsc=$3; ref=$4; out=$5; py=${PYTHON:-python}
mkdir -p "$out"
munge() {
  "$py" "$ldsc/munge_sumstats.py" --sumstats "$1" --out "$out/$2" \
    --snp SNP --a1 A1 --a2 A2 --p P --N-col N --signed-sumstats BETA,0 \
    --merge-alleles "$ref/w_hm3.snplist" --chunksize 500000
}
munge "$1" NB
munge "$2" glioma
"$py" "$ldsc/ldsc.py" --rg "$out/NB.sumstats.gz,$out/glioma.sumstats.gz" \
  --ref-ld-chr "$ref/eur_w_ld_chr/" --w-ld-chr "$ref/eur_w_ld_chr/" --out "$out/rg"
