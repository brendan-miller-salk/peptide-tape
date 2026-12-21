#!/usr/bin/env bash
# Build the synthetic example and run every command on it (a few seconds).
# Usage: bash examples/run_example.sh   (after `pip install -e ".[spectra]"`)
set -euo pipefail
cd "$(dirname "$0")"
python build_example.py
D=data; O=out
Q="--query $D/query.tsv --gene-col gene_name"

peptape count       $Q --out $O/counts.csv
peptape ladder      $Q --psms $D/psms.tsv --preset generic --spectra $D/example.mgf \
                        --label none --outdir $O/ladder
peptape specificity $Q --reference $D/reference.fasta --out $O/specificity.csv
peptape cds-overlap $Q --orf-gtf $D/orfs.gtf --annotation-gtf $D/annotation.gtf \
                        --exclude-source ORFcaller --out $O/cds_overlap.csv \
                        --peptides-out $O/cds_overlap_peptides.csv --bed-out $O/peptides.bed
peptape discriminate --specificity $O/specificity.csv --psms $D/psms.tsv \
                        --preset generic --spectra $D/example.mgf --out $O/discriminate.csv
peptape calibrate   --psms $D/psms.tsv --preset generic --spectra $D/example.mgf \
                        --reference $D/reference.fasta --n-decoys 5 --outdir $O/calibrate
peptape rollup --counts $O/counts.csv --ladder $O/ladder/ladder_proteins.csv \
                   --specificity $O/specificity.csv --cds-overlap $O/cds_overlap.csv \
                   --out $O/peptide_evidence.csv
echo
column -s, -t < $O/peptide_evidence.csv
echo
echo "discriminating ions for the ambiguous entries:"
column -s, -t < $O/discriminate.csv
echo
echo "fragment error, measured (calibrate):"
column -s, -t < $O/calibrate/calibration.csv | cut -c1-160
