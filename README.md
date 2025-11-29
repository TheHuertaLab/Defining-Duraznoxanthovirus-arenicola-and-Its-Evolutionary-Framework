# Phage Genome Analysis Pipeline

Complete workflow for analyzing phage genomes: from annotation to orthology detection to positive selection analysis.

## Overview

This pipeline processes phage genomes through two main stages:

1. **Sequence Preparation** (`prep_sequences.sh`)

   - Pharokka annotation with circular linearization
   - Circular genome correction (recovers split genes at boundaries)
   - Output: CDS and protein sequences ready for analysis

2. **Selection Analysis** (`selection_pipeline.py` from `old_data/`)
   - OrthoFinder: identify orthogroups across genomes
   - MACSE: codon-aware multiple sequence alignment
   - IQ-TREE: phylogenetic tree inference
   - HyPhy MEME: positive selection detection
   - PAML CodeML: dN/dS analysis (M7 vs M8 models)

## Prerequisites

### Conda Environment

Create the required environment with all tools:

```bash
conda create -n select_env -y \
  orthofinder diamond mafft iqtree codeml \
  hyphy biopython
```

### Required Files/Paths

- Pharokka database: `/Users/pjoglekar/work/software/pharokka_database`
- MACSE JAR: `/Users/pjoglekar/work/software/bin/macse_v2.07.jar`
- Miniforge installation: `/Users/pjoglekar/miniforge3`

### Input Data

- FASTA files with phage genomes (`.fasta` or `.fa` extension)

## Step 1: Prepare Sequences

Run the sequence preparation pipeline to annotate genomes and correct circular artifacts.

##First, ensure the conda environment is activated:

conda activate pharokka_env

### Usage

```bash
bash prep_sequences.sh \
  --genomes_dir /path/to/phage/genomes \
  --output_dir /path/to/output \
  --pharokka_db /Users/pjoglekar/work/software/pharokka_database \
  [--threads 16]
```

### Required Arguments

| Argument        | Description                             |
| --------------- | --------------------------------------- |
| `--genomes_dir` | Directory containing phage FASTA files  |
| `--output_dir`  | Output directory for prepared sequences |
| `--pharokka_db` | Path to Pharokka database               |

### Optional Arguments

| Argument    | Description           | Default |
| ----------- | --------------------- | ------- |
| `--threads` | Number of CPU threads | 8       |

### Output Structure

```
output_dir/
├── part1_sequences/
│   ├── pharokka_out/           # Raw Pharokka outputs
│   ├── cds_files/              # Corrected CDS sequences
│   ├── faa_files/              # Protein sequences
│   ├── correction_reports/     # Circular correction details
│   └── prep_summary.txt        # Summary statistics
```

### Example

```bash
bash prep_sequences.sh \
  --genomes_dir /Users/pjoglekar/work/AOV_paper/Xphi_fasta \
  --output_dir /Users/pjoglekar/work/results \
  --pharokka_db /Users/pjoglekar/work/software/pharokka_database \
  --threads 16
```

## Step 2: Run Selection Analysis

Once sequences are prepared, run the complete analysis pipeline:
OrthoFinder → MACSE → IQ-TREE → HyPhy → PAML

### Usage

First, activate the conda environment:

```bash
source /Users/pjoglekar/miniforge3/etc/profile.d/conda.sh
conda activate select_env
```

Then run the pipeline:

```bash
cd /Users/pjoglekar/work/AOV_paper/mexico_phages

python3 old_data/selection_pipeline.py \
  --proteomes /path/to/output/part1_sequences/faa_files \
  --cds /path/to/output/part1_sequences/cds_files \
  --outdir /path/to/selection_results \
  --macse /Users/pjoglekar/work/software/bin/macse_v2.07.jar \
  --threads 16 \
  --orthofinder-opts "-A mafft"
```

### Required Arguments

| Argument      | Description                                         |
| ------------- | --------------------------------------------------- |
| `--proteomes` | Protein FASTA directory (from Step 1: `faa_files/`) |
| `--cds`       | CDS FASTA directory (from Step 1: `cds_files/`)     |
| `--outdir`    | Output directory for analysis results               |

### Optional Arguments

| Argument             | Description                                                    | Default              |
| -------------------- | -------------------------------------------------------------- | -------------------- |
| `--macse`            | Path to MACSE JAR file                                         | `$MACSE_JAR` env var |
| `--threads`          | Number of CPU threads                                          | 4                    |
| `--orthofinder-opts` | Extra OrthoFinder options                                      | `-A mafft`           |
| `--start-from`       | Resume from stage: `orthofinder`, `macse`, `tree`, `selection` | `orthofinder`        |

### Output Structure

```
outdir/
├── OrthoFinder_Results/
│   ├── Orthogroups/           # Orthogroup assignments
│   ├── Orthogroups_Sequences/ # OG FASTA files
│   ├── Phylogenetic_Hierarchical_Orthogroups/
│   └── Gene_Trees/
├── MACSE_Results/
│   ├── alignments/            # Codon alignments
│   ├── trees/                 # ML trees from alignments
│   └── logs/
├── Selection_Results/
│   ├── Phi_Results/           # Recombination detection
│   ├── HyPhy_Results/         # Positive selection (MEME)
│   ├── PAML_Results/          # dN/dS analysis (M7 vs M8)
│   └── summary_statistics.txt
└── selection_results.txt      # Final results summary
```

### Example

```bash
source /Users/pjoglekar/miniforge3/etc/profile.d/conda.sh
conda activate select_env

cd /Users/pjoglekar/work/AOV_paper/mexico_phages

python3 old_data/selection_pipeline.py \
  --proteomes /Users/pjoglekar/work/results/part1_sequences/faa_files \
  --cds /Users/pjoglekar/work/results/part1_sequences/cds_files \
  --outdir /Users/pjoglekar/work/results/selection_results \
  --macse /Users/pjoglekar/work/software/bin/macse_v2.07.jar \
  --threads 16 \
  --orthofinder-opts "-A mafft"
```

## Step 3: Statistical Analysis (Optional)

After selection analysis is complete, generate publication-ready statistics and figures:

### Calculate LRT (Likelihood Ratio Test)

```bash
R -e "rmarkdown::render('calculate_lrt.Rmd', params=list(results_dir='selection_results/'))"
```

### Analyze PSS (Positive Selection Sites)

```bash
R -e "rmarkdown::render('analyze_pss.Rmd', params=list(results_dir='selection_results/'))"
```

These R scripts will generate:

- Statistical summaries
- Publication figures
- Tables of positively selected sites

## Key Features

### Circular Genome Handling

The `circular_correction.py` script automatically:

- Detects CDS sequences without proper stop codons
- Identifies genes split at genome boundaries
- Reconstructs full-length sequences using circular genome information
- Validates all sequences end in proper stop codons (TAA, TAG, TGA)

### Quality Control

The pipeline includes:

- Validation of sequence integrity
- Orthogroup quality metrics
- Alignment statistics
- Selection signal confidence scores

### Resume Capability

If the pipeline is interrupted, you can resume from any stage:

```bash
python3 old_data/selection_pipeline.py \
  --proteomes ... \
  --cds ... \
  --outdir ... \
  --start-from macse    # Skip OrthoFinder, resume from MACSE
```

## Troubleshooting

### "orthofinder not found"

Make sure conda environment is activated:

```bash
source /Users/pjoglekar/miniforge3/etc/profile.d/conda.sh
conda activate select_env
```

### "MACSE JAR not found"

Verify path is correct:

```bash
ls -l /Users/pjoglekar/work/software/bin/macse_v2.07.jar
```

### OrthoFinder results not found

The Results\_\* directory is created under the input proteomes directory. Check:

```bash
find /path/to/faa_files -name "Results_*" -type d
```

## Citation

If you use this pipeline, please cite:

- **Pharokka**: Eddy et al. (2023)
- **OrthoFinder**: Emms & Kelly (2019)
- **MACSE**: Ranwez et al. (2011)
- **PAML**: Yang (2007)
- **HyPhy**: Pond et al. (2005)

## Contact

For questions or issues, see SETUP_GUIDE.md for detailed configuration instructions.
