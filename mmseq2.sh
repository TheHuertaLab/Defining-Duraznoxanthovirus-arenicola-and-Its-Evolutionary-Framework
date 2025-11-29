#!/bin/bash

source /Users/pjoglekar/miniforge3/etc/profile.d/conda.sh

conda activate /Users/pjoglekar/miniconda3/envs/mmseq_env

# Input and output paths
input=$1
output_dir="mmseqs_50_50_all"
db_path="${output_dir}/db"
cluster_db_path="${output_dir}/cluster_results"
mmseqs_output="${output_dir}/mmseqs_output.tsv"
tmp_dir="${output_dir}/tmp"

# Create directories
mkdir -p "$db_path" "$cluster_db_path" "$tmp_dir"

# Step 1: Create MMseqs database from FASTA
echo "Step 1: Creating MMseqs database..."
mmseqs createdb "$input" "${db_path}/proteome"

# Step 2: Cluster the database
echo "Step 2: Running clustering..."
mmseqs cluster "${db_path}/proteome" "${cluster_db_path}/clusters" "$tmp_dir" \
    --min-seq-id 0.70 \
    -c 0.50 \
    -s 7.5 \
    --cov-mode 0 \
    --cluster-mode 0 \
    --threads 16

# Step 3: Create TSV output (cluster assignments)
echo "Step 3: Creating TSV output..."
mmseqs createtsv "${db_path}/proteome" "${db_path}/proteome" "${cluster_db_path}/clusters" "$mmseqs_output"

# Clean up temporary files
rm -rf "$tmp_dir"

echo "Done! Results in $output_dir"
echo "  - Database: $db_path"
echo "  - Cluster results: $cluster_db_path"
echo "  - Cluster assignments: $mmseqs_output"