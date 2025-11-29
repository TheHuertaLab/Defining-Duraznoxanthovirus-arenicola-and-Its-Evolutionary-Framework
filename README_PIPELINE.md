# Pangenome core-extraction pipeline — instructions

## Purpose

These instructions explain how to reproduce the core-protein extraction steps used in this project. The goal is to identify single-copy orthologous protein clusters present across all genomes and prepare one FASTA per cluster (one sequence per genome) for downstream per-gene analyses.

Directory layout (this folder)

- `all_proteins_unique.faa` — combined protein FASTA (input; not included here). Header format must include a genome identifier as a prefix (e.g. `GENOME|seqid`).
- `mmseqs_50_50/cluster_res_cluster.tsv` — MMseqs2 cluster map (rep -> members). Produced by MMseqs2 clustering.
- `used_clusters.txt` — list of cluster representative IDs chosen as core clusters.
- `core_fasta/` — output: one FASTA per cluster with exactly one sequence per genome (created by `create_core_fastas.py`).
- scripts:
  - `create_core_fastas.py` — select the single representative (longest) per genome per cluster and write per-cluster FASTAs.
  - `concat_single_reps.py` — helper to produce a concatenated FASTA of those representatives (kept for reference);
  - `concat_core_from_mmseqs.py` — optional helper that preserves paralogs as numbered slots (kept for reference).

## Prerequisites

- Python 3.8+ (scripts use standard library only)
- MMseqs2 (to produce the cluster map; not invoked by these scripts)
- MAFFT (for sequence alignment) - available in conda environment: `/Users/pjoglekar/miniforge3/envs/mafft_env`
- trimAl (for alignment trimming) - available in conda environment: `/Users/pjoglekar/miniforge3/envs/trimai_env`
- IQ-TREE (for phylogenetic inference) - available in conda environment: `/Users/pjoglekar/miniforge3/envs/iqtree_env`

## Key steps (what to run)

1. Verify FASTA headers

   Ensure `all_proteins_unique.faa` uses a consistent header scheme where the genome identifier appears before the first `|`. Example header:

   > GENOME_NAME|SOME_SEQ_ID additional fields

   If the header format differs, adapt the `genome_from_seqid` function in `create_core_fastas.py`.

2. Choose core clusters

   Produce a file `used_clusters.txt` that lists cluster representative IDs (one per line) for clusters present in all genomes. This can be done by parsing the cluster map and counting unique genome prefixes per cluster. The code used in the analysis produced this file; keep it in the working folder.

3. Create per-cluster FASTAs (single representative per genome)

   Run:

   ```bash
   python3 create_core_fastas.py \
     --cluster-map mmseqs_50_50/cluster_res_cluster.tsv \
     --fasta all_proteins_unique.faa \
     --used used_clusters.txt \
     --outdir core_fasta
   ```

4. Align each FASTA in `core_fasta/` with MAFFT and trim with trimAl:

   ```bash
   # Create output directories
   mkdir -p core_aln core_trim

   # Align and trim each cluster
   for file in core_fasta/*.fa; do
       base=$(basename "$file" .fa)
       echo "Processing $base..."

       # MAFFT alignment (using conda environment)
       /Users/pjoglekar/miniforge3/envs/mafft_env/bin/mafft --auto "$file" > "core_aln/${base}.aln.fa"

       # trimAl trimming (using conda environment)
       /Users/pjoglekar/miniforge3/envs/trimai_env/bin/trimal -automated1 -in "core_aln/${base}.aln.fa" -out "core_trim/${base}.trim.fa"
   done
   ```

5. Concatenate trimmed alignments and run IQ-TREE:

   ```bash
   # Concatenate trimmed alignments
   python3 concat_trimmed.py --indir core_trim --out concatenated_trimmed_fixed.faa --part partitions_amass_fixed.txt

   # Convert to IQ-TREE partition format
   awk 'NF{print "PROT, " $0}' partitions_amass_fixed.txt > partitions_iqtree.txt

   # Run IQ-TREE (using conda environment)
   /Users/pjoglekar/miniforge3/envs/iqtree_env/bin/iqtree -s concatenated_trimmed_fixed.faa -spp partitions_iqtree.txt -m MFP -bb 1000 -alrt 1000 -nt 16 -pre pan_genome_iqtree
   ```

## Files to keep for reproducibility

- `used_clusters.txt`
- `core_fasta/` (per-cluster FASTAs)
- `core_aln/` and `core_trim/` (alignments and trimmed alignments)
- `concatenated_trimmed_fixed.faa` (final concatenated alignment)
- `partitions_iqtree.txt` (partition file used for tree inference)
- `pan_genome_iqtree.*` (IQ-TREE outputs)

## Script documentation

# README: scripts, usage and reproducibility notes

Purpose

---

This document lists and documents the scripts used in the pangenome core-extraction pipeline and gives exact examples and expected inputs/outputs so other researchers can reproduce the pipeline on a different set of genomes.

Layout and assumptions

---

- A combined protein FASTA is required as input (example filename used here: `all_proteins_unique.faa`). Headers must include a genome identifier as a prefix separated by `|` (for example: `GENOME|id`). If your header convention differs, the header-parsing helper in `create_core_fastas.py` must be adapted.
- A clustering result from MMseqs2 is assumed to exist (`mmseqs_50_50/cluster_res_cluster.tsv`) where each line maps a representative sequence ID to a member sequence ID.

Scripts in this directory (detailed)

---

Below are the scripts present in `pan_genome/`. For each script I document: purpose, inputs, outputs, command-line usage, important assumptions, and any postconditions.

1.  create_core_fastas.py

    - Purpose: For a chosen set of MMseqs cluster representatives (one per cluster), select a single representative sequence per genome (prefers the longest sequence) and write one FASTA per cluster containing the chosen sequences. These per-cluster FASTAs are the canonical input for alignment and trimming.
    - Inputs:
      - `--cluster-map` : path to MMseqs `cluster_res_cluster.tsv` file (rep -> members mapping)
      - `--fasta` : combined protein FASTA with headers like `GENOME|seqid`
      - `--used` : file with one cluster representative per line (e.g., `used_clusters.txt`)
      - `--outdir` : output directory for per-cluster FASTAs
    - Outputs:
      - `outdir/<rep>.fa` : FASTA file with one entry per genome. Each header is written as `>GENOME|<seqid>` where `GENOME` is the prefix (left of first `|`) and `<seqid>` is the chosen sequence id.
    - Usage example:
      ```bash
      python3 create_core_fastas.py \
         --cluster-map mmseqs_50_50/cluster_res_cluster.tsv \
         --fasta all_proteins_unique.faa \
         --used used_clusters.txt \
         --outdir core_fasta
      ```
    - Important details:
      - The script infers genome by splitting the sequence id at the first `|` (see `genome_from_seqid()`); if your headers use a different separator, change that helper.
      - It picks the longest sequence for each genome among cluster members (ties resolved arbitrarily by order).

2.  concat_single_reps.py

    - Purpose: Produce a simple concatenated FASTA of the single representatives (one sequence per genome, concatenated in a fixed order). This is useful for quick exploratory analyses when per-gene align/trim is not performed.
    - Inputs:
      - `--cluster-map` : same cluster map file as above
      - `--fasta` : combined FASTA
      - `--outdir` : output directory (script will write `concatenated_single_reps.faa` and a partition-like file)
    - Outputs:
      - `concatenated_single_reps.faa` : a simple concatenation where each cluster contributes a block, headers are genome keys
      - `partitions_single_reps.txt` : positions for each cluster
    - Usage example:
      ```bash
      python3 concat_single_reps.py --cluster-map mmseqs_50_50/cluster_res_cluster.tsv --fasta all_proteins_unique.faa --outdir pan_genome
      ```
    - Important details:
      - This script assumes headers and genome keys are consistent; it's a convenient helper but the recommended reproducible approach is to run align+trim per cluster and then concatenate trimmed alignments.

3.  concat_trimmed.py
    - Purpose: Concatenate per-cluster trimmed alignments (e.g., after MAFFT + trimAl) into a supermatrix and write a partition file in IQ-TREE style.
    - Inputs:
      - `--indir` : directory of trimmed alignments (files named `<cluster>.trim.fa`)
      - `--out` : concatenated FASTA output path
      - `--part` : partition file output path
    - Outputs:
      - concatenated supermatrix FASTA (headers are genome-only keys)
      - partition file in simple IQ-TREE `P1 = start-end` format (script writes `P<i> = start-end` lines)
    - Important details and robustness:
      - The script normalizes headers using the genome prefix (left of `|`) so that small header differences between per-cluster files do not break concatenation. This is important because different alignment/trim runs can preserve slightly different seqid tokens.
      - The produced partition file may need minimal editing to be IQ-TREE compatible (prefix with `PROT, `) or use the provided helper to convert it to IQ-TREE format (see the example below).

Supplementary scripts and helpers

---

- There are a few other utility scripts in the folder for diagnostics and alternate concatenation strategies; inspect their docstrings at the top of each file for details.

Recommended full workflow to reproduce for a new dataset

---

1.  Produce a combined protein FASTA `all_proteins_unique.faa` where each sequence header includes a genome prefix (`GENOME|id`).
2.  Run MMseqs2 clustering to produce `cluster_res_cluster.tsv` (representative -> member mapping). Keep the full mapping file and the representative IDs.
3.  From the cluster map, find strict core clusters (clusters with one or more members from every genome). Write the representative IDs of those clusters to `used_clusters.txt`.
4.  Run `create_core_fastas.py` to produce per-cluster FASTAs (one sequence per genome, chosen as the longest representative per genome):

```bash
python3 create_core_fastas.py --cluster-map mmseqs_50_50/cluster_res_cluster.tsv --fasta all_proteins_unique.faa --used used_clusters.txt --outdir core_fasta
```

5.  Align each FASTA in `core_fasta/` with MAFFT and trim with trimAl:

```bash
# Create output directories
mkdir -p core_aln core_trim

# Align and trim each cluster
for file in core_fasta/*.fa; do
    base=$(basename "$file" .fa)
    echo "Processing $base..."

    # MAFFT alignment (using conda environment)
    /Users/pjoglekar/miniforge3/envs/mafft_env/bin/mafft --auto "$file" > "core_aln/${base}.aln.fa"

    # trimAl trimming (using conda environment)
    /Users/pjoglekar/miniforge3/envs/trimai_env/bin/trimal -automated1 -in "core_aln/${base}.aln.fa" -out "core_trim/${base}.trim.fa"
done
```

6.  Concatenate trimmed alignments using `concat_trimmed.py` (writes `concatenated_trimmed_fixed.faa` and a partition file):

```bash
python3 concat_trimmed.py --indir core_trim --out concatenated_trimmed_fixed.faa --part partitions_amass_fixed.txt
```

7.  Convert the partition file to IQ-TREE partition syntax (prefix each line with `PROT, `) before running IQ-TREE, or use the partition file produced by helper scripts in this directory.

8.  Run IQ-TREE with the concatenated alignment and the partition file. Example used in this project:

```bash
/Users/pjoglekar/miniforge3/envs/iqtree_env/bin/iqtree -s concatenated_trimmed_fixed.faa -spp partitions_iqtree.txt -m MFP -bb 1000 -alrt 1000 -nt 16 -pre pan_genome_iqtree
```

## Reproducibility notes and common pitfalls

- Header consistency is critical. The scripts assume the genome key is the text before the first `|` in the FASTA header. If your FASTA headers differ, update `genome_from_seqid()` in `create_core_fastas.py` and the header normalization in `concat_trimmed.py`.
- Partition files: IQ-TREE expects a type prefix (e.g., `PROT,`) for protein partition files. The concatenation helper writes `P1 = start-end` lines; these should be prefixed with `PROT, ` to make `-spp` accept them.
- Keep intermediate directories (`core_fasta/`, `core_aln/`, `core_trim/`) for traceability. If you want a minimal folder to distribute, collect only `used_clusters.txt`, `core_fasta/`, `concatenated_trimmed_fixed.faa`, `partitions_iqtree.txt`, and `pan_genome_iqtree.*`.

```

```
