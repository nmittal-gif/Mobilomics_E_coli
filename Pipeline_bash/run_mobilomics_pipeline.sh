#!/bin/bash

set -euo pipefail

# ==============================================================================
# PATH DEFINITIONS
# ==============================================================================
BASE_DIR="/Users/neha/iResearch_Genomic_Mobilomics/Pipeline_bash"
SCRIPT_DIR="$BASE_DIR/scripts"
OUTPUT_DIR="$BASE_DIR/Results"
GENOME_DIR="$BASE_DIR/Data_Files/genomes"

#PATH DEFINITIONS
GENOME_OUT="${OUTPUT_DIR}/global_mobilome_analysis"
ABRICATE_OUT="${OUTPUT_DIR}/abricate_analysis"
MOB_OUT="${OUTPUT_DIR}/mob_output"
ANALYSIS_OUT="${OUTPUT_DIR}/comparsion_analysis"

# Create all required output directories
mkdir -p "$GENOME_OUT" "$ABRICATE_OUT" "$MOB_OUT" "$ANALYSIS_OUT"

# ==============================================================================
# # STEP 1: GENOME ANALYSIS
# ==============================================================================

python3 "$SCRIPT_DIR/analyze_global_mobilome_distribution.py" \
  --output "$GENOME_OUT" \
  --genomes "$GENOME_DIR" \
  --risk "$BASE_DIR/Data_Files/Top_High_Risk_Genomes_Final.csv"

# ==============================================================================
# STEP 2: ABRICATE ANALYSIS
# ==============================================================================

# Run ABRicate for AMR gene detection
abricate --db resfinder "${GENOME_DIR}"/*.fna > "${ABRICATE_OUT}/First_AMR_results.tsv"
# Summarize AMR results
abricate --summary "${ABRICATE_OUT}/First_AMR_results.tsv" > "${ABRICATE_OUT}/AMR_Summary.tsv"
# Run ABRicate for virulence gene detection
abricate --db vfdb "${GENOME_DIR}"/*.fna > "${ABRICATE_OUT}/First_Virulence_results.tsv"
# Summarize virulence results
abricate --summary "${ABRICATE_OUT}/First_Virulence_results.tsv" > "${ABRICATE_OUT}/Virulence_Summary.tsv"
# Run ABRicate for plasmid detection
abricate --db plasmidfinder "${GENOME_DIR}"/*.fna > "${ABRICATE_OUT}/plasmids_results.tsv"
# Summarize plasmid results
abricate --summary "${ABRICATE_OUT}/plasmids_results.tsv" > "${ABRICATE_OUT}/Plasmid_Summary.tsv"

# ==============================================================================
# STEP 3: MOB-SUITE ANALYSIS
# ==============================================================================

for file in "${GENOME_DIR}"/*.fna; do
    name=$(basename "$file" .fna)
    mob_recon -i "$file" -o "${MOB_OUT}/mob_${name}" --force 
done

# ==============================================================================
# STEP 4: FINAL COMPARATIVE ANALYSIS
# ==============================================================================

python3 "$SCRIPT_DIR/comparsion_script.py" \
  --metadata "$BASE_DIR/Data_Files/Top_High_Risk_Genomes_Final.csv" \
  --virulence "$ABRICATE_OUT/Virulence_Summary.tsv" \
  --amr "$ABRICATE_OUT/AMR_Summary.tsv" \
  --plasmid "$ABRICATE_OUT/Plasmid_Summary.tsv" \
  --output "$ANALYSIS_OUT" \
  --mob "$MOB_OUT"



