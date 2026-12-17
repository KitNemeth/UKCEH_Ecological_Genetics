#!/bin/bash

VCF="Variants_all_GMCF8-HCT0.2_All_NGS4617_SM0.9_MAF0.05_SP0.8_NoDups.vcf"
POP_DIR="$HOME/PopFiles"
OUT_DIR="$HOME/FST_results"

mkdir -p "$OUT_DIR"

# read all population files safely (handles spaces)
mapfile -t POPFILES < <(find "$POP_DIR" -name "*.txt")

NUM_POP=${#POPFILES[@]}

for ((i=0; i<NUM_POP; i++)); do
  for ((j=i+1; j<NUM_POP; j++)); do

    POP1="${POPFILES[i]}"
    POP2="${POPFILES[j]}"

    POP1_NAME=$(basename "$POP1" .txt)
    POP2_NAME=$(basename "$POP2" .txt)

    OUT_FILE="$OUT_DIR/${POP1_NAME}_vs_${POP2_NAME}_FST"

    vcftools --vcf "$VCF" \
             --weir-fst-pop "$POP1" \
             --weir-fst-pop "$POP2" \
             --out "$OUT_FILE"

    echo "Finished FST for $POP1_NAME vs $POP2_NAME"

  done
done