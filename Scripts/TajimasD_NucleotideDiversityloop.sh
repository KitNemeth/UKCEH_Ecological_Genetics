#!/bin/bash

VCF="Variants_all_GMCF8-HCT0.2_NoDups.recode.vcf"

POP_DIR="$HOME/PopFiles"
OUT_DIR="$HOME/diversity_results_unfiltered"

mkdir -p "$OUT_DIR"

mapfile -t POPFILES < <(find "$POP_DIR" -name "*.txt")

for POP in "${POPFILES[@]}"; do

  POP_NAME=$(basename "$POP" .txt)

  vcftools --vcf "$VCF" \
           --keep "$POP" \
           --site-pi \
           --out "$OUT_DIR/${POP_NAME}"

  vcftools --vcf "$VCF" \
           --keep "$POP" \
           --TajimaD 100000000 \
           --out "$OUT_DIR/${POP_NAME}"

  echo "Finished diversity stats for $POP_NAME"

done