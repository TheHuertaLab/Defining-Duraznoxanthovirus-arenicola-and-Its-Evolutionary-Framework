#!/bin/bash
set -euo pipefail

###############################################################################
# prep_sequences.sh
#
# Part 1: Sequence Preparation Pipeline
# 
# Orchestrates:
# 1. Pharokka phage annotation with consistent linearization (--dnaapler)
# 2. Circular correction to recover split genes at genome boundaries
# 3. File renaming and organization (CDS + protein sequences)
#
# Usage:
#   bash prep_sequences.sh \
#     --genomes_dir /path/to/phages \
#     --output_dir /path/to/output \
#     --pharokka_db /path/to/pharokka_db \
#     [--threads 8]
#
# Output structure:
#   output_dir/
#     pharokka_out/          (raw Pharokka outputs)
#     cds_files/             (corrected CDS sequences)
#     faa_files/             (protein sequences)
#     correction_reports/    (circular correction reports)
#     prep_summary.txt       (summary statistics)
###############################################################################

# Logging functions
log_info() {
    echo "[INFO] $@" >&2
}

log_error() {
    echo "[ERROR] $@" >&2
}

log_success() {
    echo "[SUCCESS] $@" >&2
}

# Argument parsing
GENOMES_DIR=""
OUTPUT_DIR=""
PHAROKKA_DB=""
THREADS=8
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

while [[ $# -gt 0 ]]; do
    case $1 in
        -g|--genomes_dir)
            GENOMES_DIR="$2"
            shift 2
            ;;
        -o|--output_dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -d|--pharokka_db)
            PHAROKKA_DB="$2"
            shift 2
            ;;
        -t|--threads)
            THREADS="$2"
            shift 2
            ;;
        *)
            log_error "Unknown option: $1"
            exit 1
            ;;
    esac
done

# Validate inputs
if [[ -z "$GENOMES_DIR" ]] || [[ -z "$OUTPUT_DIR" ]] || [[ -z "$PHAROKKA_DB" ]]; then
    log_error "Missing required arguments"
    log_error "Usage: bash prep_sequences.sh -g GENOMES_DIR -o OUTPUT_DIR -d PHAROKKA_DB"
    exit 1
fi

if [[ ! -d "$GENOMES_DIR" ]]; then
    log_error "Genomes directory not found: $GENOMES_DIR"
    exit 1
fi

if [[ ! -d "$PHAROKKA_DB" ]]; then
    log_error "Pharokka database not found: $PHAROKKA_DB"
    exit 1
fi

# Create output directories
mkdir -p "$OUTPUT_DIR"/{pharokka_out,cds_files,faa_files,correction_reports}

log_info "=========================================="
log_info "Part 1: Sequence Preparation"
log_info "=========================================="
log_info "Genomes: $GENOMES_DIR"
log_info "Output dir: $OUTPUT_DIR"
log_info "Pharokka DB: $PHAROKKA_DB"
log_info "Threads: $THREADS"

# Count genomes
GENOME_COUNT=$(find "$GENOMES_DIR" -maxdepth 1 \( -name "*.fasta" -o -name "*.fa" -o -name "*.fna" \) | wc -l)
log_info "Found $GENOME_COUNT phage genomes"

if [[ $GENOME_COUNT -eq 0 ]]; then
    log_error "No FASTA files found in $GENOMES_DIR"
    exit 1
fi

###############################################################################
# Step 1: Pharokka Annotation
###############################################################################

log_info ""
log_info "Step 1: Running Pharokka annotation..."

PHAROKKA_SUCCESS=0
PHAROKKA_FAIL=0

for genome_file in "$GENOMES_DIR"/*.fasta "$GENOMES_DIR"/*.fa "$GENOMES_DIR"/*.fna; do
    [[ ! -f "$genome_file" ]] && continue
    
    BASENAME=$(basename "$genome_file" | sed 's/\.[^.]*$//')
    log_info "  Processing: $BASENAME"
    
    OUTPUT_PREFIX="$OUTPUT_DIR/pharokka_out/$BASENAME"
    
    if pharokka.py -i "$genome_file" \
                   -o "$OUTPUT_PREFIX" \
                   -d "$PHAROKKA_DB" \
                   -t "$THREADS" \
                   --dnaapler \
                   --force \
                   -f > /dev/null 2>&1; then
        log_info "    ✓ Success"
        ((PHAROKKA_SUCCESS++))
    else
        log_error "    ✗ Failed"
        ((PHAROKKA_FAIL++))
    fi
done

log_info "Pharokka: $PHAROKKA_SUCCESS succeeded, $PHAROKKA_FAIL failed"

if [[ $PHAROKKA_SUCCESS -eq 0 ]]; then
    log_error "All Pharokka runs failed!"
    exit 1
fi

###############################################################################
# Step 2: Circular Correction
###############################################################################

log_info ""
log_info "Step 2: Running circular correction..."

CORRECTION_SUCCESS=0
CORRECTION_FAIL=0
CORRECTION_SKIP=0

for phage_dir in "$OUTPUT_DIR"/pharokka_out/*/; do
    [[ ! -d "$phage_dir" ]] && continue
    
    BASENAME=$(basename "$phage_dir")
    CDS_FILE="$phage_dir/phanotate.ffn"
    GENOME_FILE="$GENOMES_DIR/${BASENAME}.fasta"
    
    # Try alternative extensions
    [[ ! -f "$GENOME_FILE" ]] && GENOME_FILE="$GENOMES_DIR/${BASENAME}.fa"
    [[ ! -f "$GENOME_FILE" ]] && GENOME_FILE="$GENOMES_DIR/${BASENAME}.fna"
    
    [[ ! -f "$CDS_FILE" ]] && {
        log_error "  CDS file not found: $CDS_FILE"
        ((CORRECTION_FAIL++))
        continue
    }
    
    [[ ! -f "$GENOME_FILE" ]] && {
        log_error "  Genome file not found for $BASENAME"
        ((CORRECTION_FAIL++))
        continue
    }
    
    log_info "  Correcting: $BASENAME"
    
    OUTPUT_CDS="$OUTPUT_DIR/cds_files/${BASENAME}_cds.fna"
    REPORT="$OUTPUT_DIR/correction_reports/${BASENAME}_correction.txt"
    
    if python3 "$SCRIPT_DIR/circular_correction.py" \
        --cds_file "$CDS_FILE" \
        --genome_fasta "$GENOME_FILE" \
        --output "$OUTPUT_CDS" \
        --report "$REPORT" \
        > /dev/null 2>&1; then
        log_info "    ✓ Success"
        ((CORRECTION_SUCCESS++))
    else
        EXIT_CODE=$?
        if [[ $EXIT_CODE -eq 2 ]]; then
            log_info "    ⊘ No corrections needed (using original)"
            ((CORRECTION_SKIP++))
            # Copy original CDS
            cp "$CDS_FILE" "$OUTPUT_CDS"
        else
            log_error "    ✗ Failed"
            ((CORRECTION_FAIL++))
            # Fallback to original
            cp "$CDS_FILE" "$OUTPUT_CDS" 2>/dev/null || true
        fi
    fi
    
    # Copy protein file
    if [[ -f "$phage_dir/phanotate.faa" ]]; then
        cp "$phage_dir/phanotate.faa" "$OUTPUT_DIR/faa_files/${BASENAME}_protein.faa"
    else
        log_error "    Warning: protein file not found for $BASENAME"
    fi
done

log_info "Circular correction: $CORRECTION_SUCCESS corrected, $CORRECTION_SKIP skipped, $CORRECTION_FAIL failed"

###############################################################################
# Step 3: Summary
###############################################################################

log_info ""
log_info "Step 3: Generating summary..."

CDS_COUNT=$(ls -1 "$OUTPUT_DIR/cds_files"/*.fna 2>/dev/null | wc -l)
FAA_COUNT=$(ls -1 "$OUTPUT_DIR/faa_files"/*.faa 2>/dev/null | wc -l)

{
    echo "=== Part 1 Sequence Preparation Summary ==="
    echo "Timestamp: $(date)"
    echo ""
    echo "Input Statistics:"
    echo "  Total genomes: $GENOME_COUNT"
    echo ""
    echo "Pharokka Annotation:"
    echo "  Succeeded: $PHAROKKA_SUCCESS"
    echo "  Failed: $PHAROKKA_FAIL"
    echo ""
    echo "Circular Correction:"
    echo "  Corrected: $CORRECTION_SUCCESS"
    echo "  Skipped (already complete): $CORRECTION_SKIP"
    echo "  Failed: $CORRECTION_FAIL"
    echo ""
    echo "Output Files:"
    echo "  CDS sequences: $CDS_COUNT"
    echo "  Protein sequences: $FAA_COUNT"
    echo ""
    echo "Output Directories:"
    echo "  Raw Pharokka: $OUTPUT_DIR/pharokka_out"
    echo "  Corrected CDS: $OUTPUT_DIR/cds_files"
    echo "  Proteins: $OUTPUT_DIR/faa_files"
    echo "  Reports: $OUTPUT_DIR/correction_reports"
} | tee "$OUTPUT_DIR/prep_summary.txt"

log_success "Part 1 complete!"
log_info "Next step: Run PRTHOFINDER, MACSE, Hyphy, and PAML using selection_pipeline.py"
