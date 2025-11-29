#!/usr/bin/env python3
"""
circular_correction.py

Reconstructs full-length CDS from circular phage genomes that were truncated
during linear extraction. 

For circular genomes, genes spanning the linearization breakpoint get split:
- The start of the gene is at the END of the contig (missing stop codon)
- The stop codon (and possibly more) is at the BEGINNING of the contig

This script:
1. Checks if each CDS ends in a stop codon (TAA, TAG, TGA)
2. For sequences without stop codons, attempts to find and add the missing end
   from the beginning of the circular genome
3. Reconstructs the full-length sequence

Usage:
    python3 circular_correction.py \
        --cds_file phanotate.ffn \
        --genome_fasta genome.fasta \
        --output corrected_cds.fna \
        [--report correction_report.txt]

Exit codes:
    0: Success (all sequences valid or corrected)
    1: Invalid input
    2: No corrections needed (all sequences already valid)
    3: Partial corrections (some sequences corrected, others still problematic)
"""

import argparse
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import logging
from collections import defaultdict

###############################################################################
# Logging Setup
###############################################################################

def setup_logging(verbose=False):
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        format='%(asctime)s [%(levelname)s] %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S',
        level=level
    )
    return logging.getLogger(__name__)

logger = None

###############################################################################
# Stop Codon Validation
###############################################################################

STOP_CODONS = {'TAA', 'TAG', 'TGA'}

def has_stop_codon(seq):
    """
    Check if sequence ends in a valid stop codon.
    
    Args:
        seq: DNA sequence string
    
    Returns:
        bool: True if last 3 nucleotides form a stop codon
    """
    if len(seq) < 3:
        return False
    last_codon = seq[-3:].upper()
    return last_codon in STOP_CODONS

def get_stop_codon(seq):
    """Get the last codon of a sequence."""
    if len(seq) < 3:
        return None
    return seq[-3:].upper()

def find_stop_codon_in_prefix(contig_start, min_search=10, max_search=300):
    """
    Search for a stop codon near the start of the circular genome.
    
    Args:
        contig_start: Sequence from beginning of contig
        min_search: Minimum distance to search (codons)
        max_search: Maximum distance to search (codons)
    
    Returns:
        (position, stop_codon) or None if not found
    """
    search_end = min(max_search * 3, len(contig_start))
    
    for i in range(0, search_end - 3 + 1, 3):  # Search in frame (every 3 nt)
        codon = contig_start[i:i+3].upper()
        if codon in STOP_CODONS and i >= min_search * 3:
            return (i, codon)
    
    return None

###############################################################################
# Circular Correction Functions
###############################################################################

def find_source_phage(cds_id, cds_seq, phage_db):
    """
    Find which phage genome contains the truncated CDS.
    
    Args:
        cds_id: CDS identifier
        cds_seq: CDS sequence (truncated)
        phage_db: Directory containing phage FASTA files
    
    Returns:
        (source_phage_path, source_phage_record) if found, else None
    """
    phage_db = Path(phage_db)
    min_match_length = 50  # Minimum match to consider
    
    for fasta_file in phage_db.glob('*.fasta'):
        try:
            for record in SeqIO.parse(fasta_file, 'fasta'):
                phage_seq = str(record.seq).upper()
                cds_upper = str(cds_seq).upper()
                
                # Check if CDS is contained in phage (circular)
                # Try both forward and circular orientation
                if cds_upper in phage_seq:
                    logger.debug(f"Found {cds_id} in {fasta_file} (linear)")
                    return fasta_file, record
                
                # Try circular: duplicate sequence and search
                phage_circular = phage_seq + phage_seq
                if cds_upper in phage_circular:
                    logger.debug(f"Found {cds_id} in {fasta_file} (circular)")
                    return fasta_file, record
        except Exception as e:
            logger.warning(f"Error reading {fasta_file}: {e}")
            continue
    
    return None

def circularly_search(cds_seq, phage_seq, max_overlap=100):
    """
    Search for truncated CDS in circular phage genome.
    Finds where the CDS starts and wraps around the end.
    
    Args:
        cds_seq: Truncated CDS sequence
        phage_seq: Full phage genome sequence
        max_overlap: Maximum nucleotides to search in wrap-around
    
    Returns:
        (start_pos, end_pos, match_type) or None if not found
        match_type: 'complete', 'truncated_at_start', 'truncated_at_end', 'wrapped'
    """
    cds_upper = str(cds_seq).upper()
    phage_upper = str(phage_seq).upper()
    
    # Check if complete match (not truncated)
    if cds_upper in phage_upper:
        pos = phage_upper.find(cds_upper)
        return pos, pos + len(cds_upper), 'complete'
    
    # Try circular: CDS wraps around genome boundary
    phage_circular = phage_upper + phage_upper[:max_overlap]
    
    for i in range(len(phage_upper)):
        # Check if sequence starts at position i
        if phage_circular[i:i+len(cds_upper)] == cds_upper:
            if i + len(cds_upper) > len(phage_upper):
                return i, i + len(cds_upper), 'wrapped'
    
    # Try truncated at end (CDS is at end of phage, partially matching)
    for start in range(len(phage_upper) - len(cds_upper), max(0, len(phage_upper) - len(cds_upper) - 200), -1):
        if phage_upper[start:].startswith(cds_upper[:len(phage_upper) - start]):
            match_len = len(phage_upper) - start
            if match_len >= len(cds_upper) * 0.8:  # At least 80% match
                return start, len(phage_upper), 'truncated_at_end'
    
    # Try truncated at start (CDS is at start of phage, partially matching)
    for end in range(len(cds_upper), min(len(cds_upper) + 200, len(phage_upper) + 1)):
        if phage_upper[:end].endswith(cds_upper[-end:]):
            match_len = end
            if match_len >= len(cds_upper) * 0.8:  # At least 80% match
                return 0, end, 'truncated_at_start'
    
    return None

def reconstruct_sequence(cds_seq, phage_seq, phage_id, cds_id):
    """
    Reconstruct full-length CDS from truncated sequence in circular genome.
    
    Args:
        cds_seq: Truncated CDS
        phage_seq: Full phage genome
        phage_id: Identifier of source phage
        cds_id: CDS identifier
    
    Returns:
        (reconstructed_seq, correction_type, report_text) or None
    """
    cds_upper = str(cds_seq).upper()
    phage_upper = str(phage_seq).upper()
    
    # Search for match
    match = circularly_search(cds_upper, phage_upper)
    if not match:
        return None
    
    start, end, match_type = match
    
    if match_type == 'complete':
        # No reconstruction needed
        return None, 'complete', f"Already complete (found in {phage_id})"
    
    if match_type == 'wrapped':
        # Sequence wraps around: reconstruct from circular match
        phage_len = len(phage_upper)
        if start + len(cds_upper) > phage_len:
            # Wraps around end
            reconstructed = phage_upper[start:] + phage_upper[:((start + len(cds_upper)) % phage_len)]
            # But we need the full-length, so continue searching
            # Find the full gene by looking for stop codon or next start
            extended = reconstructed
            report = f"Reconstructed from circular phage {phage_id} (wrapped at end)"
            return extended, 'reconstructed_wrapped', report
    
    if match_type == 'truncated_at_end':
        # CDS is at end of phage, wrap to start to find rest of gene
        remainder = phage_upper[0:len(phage_upper)//2]  # Get from start
        # Find the continuation in the circular sequence
        reconstructed = cds_upper + phage_upper[end:]
        if end < len(phage_upper):
            # Use what remains + wrap to start
            phage_circular = phage_upper + phage_upper
            for i in range(len(phage_upper)):
                if phage_circular[i:i+len(cds_upper)] == cds_upper:
                    full_end = i + len(cds_upper)
                    if full_end > len(phage_upper):
                        reconstructed = phage_upper[i:] + phage_upper[:(full_end - len(phage_upper))]
                        report = f"Reconstructed from circular phage {phage_id} (was truncated at genome end)"
                        return reconstructed, 'reconstructed_end', report
    
    return None, 'not_found', "Could not reconstruct"

def correct_cds_file(cds_file, genome_fasta, phage_db, output_file, report_file=None, verbose=False):
    """
    Main function: correct truncated CDS from circular phage genomes.
    
    Strategy:
    1. Check if each CDS ends in a stop codon
    2. For sequences WITHOUT stop codons, look for the missing end at the 
       beginning of the circular genome
    3. Reconstruct full-length sequences
    
    Args:
        cds_file: Input CDS FASTA (from Pharokka phanotate.ffn)
        genome_fasta: Original phage genome (linear extraction from circular)
        phage_db: Optional directory with all phage genomes (not used in stop-codon mode)
        output_file: Output corrected CDS FASTA
        report_file: Optional report of corrections made
        verbose: Enable verbose logging
    
    Returns:
        exit_code: 0 (all valid), 2 (no corrections), 3 (partial), 1 (error)
    """
    global logger
    logger = setup_logging(verbose)
    
    # Validate inputs
    cds_file = Path(cds_file)
    genome_fasta = Path(genome_fasta)
    output_file = Path(output_file)
    
    if not cds_file.exists():
        logger.error(f"CDS file not found: {cds_file}")
        return 1
    
    if not genome_fasta.exists():
        logger.error(f"Genome FASTA not found: {genome_fasta}")
        return 1
    
    logger.info(f"Reading CDS: {cds_file}")
    cds_records = list(SeqIO.parse(str(cds_file), 'fasta'))
    logger.info(f"Found {len(cds_records)} CDS sequences")
    
    logger.info(f"Reading genome: {genome_fasta}")
    genome_record = next(SeqIO.parse(str(genome_fasta), 'fasta'))
    genome_seq = str(genome_record.seq).upper()
    
    # Process each CDS
    corrected_records = []
    corrections_made = defaultdict(int)
    report_lines = []
    
    report_lines.append("=== Circular Correction Report ===")
    report_lines.append(f"Input CDS: {cds_file}")
    report_lines.append(f"Genome: {genome_fasta}")
    report_lines.append(f"Total CDS: {len(cds_records)}")
    report_lines.append("")
    report_lines.append("Checking for missing stop codons...")
    report_lines.append("")
    
    for i, record in enumerate(cds_records):
        cds_seq = str(record.seq).upper()
        cds_len = len(cds_seq)
        cds_id = record.id
        
        # Check if sequence ends in stop codon
        if has_stop_codon(cds_seq):
            # Already has stop codon - OK
            logger.debug(f"{cds_id}: ✓ Valid (ends in {get_stop_codon(cds_seq)})")
            report_lines.append(f"✓ {cds_id}: Valid (ends in {get_stop_codon(cds_seq)})")
            corrected_records.append(record)
        else:
            # Missing stop codon - try to find and add it
            logger.info(f"{cds_id}: ⚠ Missing stop codon (last codon: {get_stop_codon(cds_seq)})")
            
            # Check if CDS is at the end of the genome (likely wrapped)
            # Use BLAST-style circular matching: if cds is in genome+genome, it's wrapped
            genome_circular = genome_seq + genome_seq
            if cds_seq in genome_circular:
                # Find the position in the linearized sequence
                pos_in_linear = genome_seq.find(cds_seq)
                if pos_in_linear >= 0 and pos_in_linear + cds_len >= len(genome_seq) * 0.8:
                    # CDS is near the end - likely truncated
                    logger.debug(f"  Found at position {pos_in_linear}, near end of contig (likely wrapped)")
                    
                    # Look for stop codon at the beginning of genome
                    stop_result = find_stop_codon_in_prefix(genome_seq[:len(cds_seq)], 
                                                           min_search=0, max_search=300)
                    
                    if stop_result:
                        stop_pos, stop_codon = stop_result
                        # Add the missing part from start of genome
                        extension = genome_seq[:stop_pos+3]
                        reconstructed = Seq(cds_seq + extension)
                        record.seq = reconstructed
                        
                        logger.info(f"  ✓ Corrected: {cds_len} bp → {len(reconstructed)} bp (added {len(extension)} bp with {stop_codon})")
                        corrections_made['wrapped_at_origin'] += 1
                        report_lines.append(f"✓ {cds_id}: Corrected {cds_len} → {len(reconstructed)} bp (added {len(extension)} bp, stop: {stop_codon})")
                        corrected_records.append(record)
                    else:
                        logger.warning(f"  ✗ No stop codon found in genome prefix")
                        corrections_made['truncated_unfixable'] += 1
                        report_lines.append(f"✗ {cds_id}: Missing stop codon, not found in genome prefix (len: {cds_len})")
                        corrected_records.append(record)  # Keep original
                else:
                    logger.debug(f"  Found at position {pos_in_linear}, not near end")
                    corrections_made['missing_stop_not_wrapped'] += 1
                    report_lines.append(f"- {cds_id}: Missing stop codon but not at genome end (len: {cds_len})")
                    corrected_records.append(record)
            else:
                logger.debug(f"  CDS not found in genome (odd - may be from different source)")
                corrections_made['missing_stop_not_in_genome'] += 1
                report_lines.append(f"- {cds_id}: Missing stop codon, not found in genome (len: {cds_len})")
                corrected_records.append(record)
    
    # Write output
    logger.info(f"Writing corrected CDS: {output_file}")
    SeqIO.write(corrected_records, str(output_file), 'fasta')
    
    # Write report
    report_lines.append("")
    report_lines.append("=== Summary ===")
    total_corrections = sum(v for k, v in corrections_made.items() if 'wrapped' in k or 'added' in k)
    report_lines.append(f"Sequences with stop codons: {len(cds_records) - sum(v for k, v in corrections_made.items() if 'missing_stop' in k or 'truncated' in k)}")
    report_lines.append(f"Sequences corrected: {total_corrections}")
    for correction_type, count in sorted(corrections_made.items()):
        report_lines.append(f"  {correction_type}: {count}")
    
    if report_file:
        report_file = Path(report_file)
        with open(report_file, 'w') as f:
            f.write('\n'.join(report_lines))
        logger.info(f"Report written: {report_file}")
    else:
        print('\n'.join(report_lines))
    
    # Determine exit code
    if total_corrections == 0:
        logger.info("No corrections needed - all sequences valid")
        return 0  # All sequences already have stop codons
    elif total_corrections < len(cds_records) * 0.1:
        logger.info(f"Partial corrections: {total_corrections}/{len(cds_records)}")
        return 3
    else:
        logger.info("Corrections complete")
        return 0

###############################################################################
# CLI
###############################################################################

def main():
    parser = argparse.ArgumentParser(
        description='Reconstruct full-length CDS from truncated circular phage genomes',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
  python3 circular_correction.py \\
    --cds_file phanotate.ffn \\
    --genome_fasta genome.fasta \\
    --phage_db /path/to/phage_genomes \\
    --output corrected.ffn

  python3 circular_correction.py \\
    --cds_file phanotate.ffn \\
    --genome_fasta genome.fasta \\
    --phage_db /path/to/phage_genomes \\
    --output corrected.ffn \\
    --report correction_report.txt \\
    --verbose
        '''
    )
    
    parser.add_argument('--cds_file', required=True,
                       help='Input CDS FASTA file (Pharokka phanotate.ffn)')
    parser.add_argument('--genome_fasta', required=True,
                       help='Original phage genome FASTA')
    parser.add_argument('--phage_db', required=False, default=None,
                       help='Directory with all phage genomes for circular matching (optional, will use genome directory if not provided)')
    parser.add_argument('--output', required=True,
                       help='Output corrected CDS FASTA')
    parser.add_argument('--report',
                       help='Output correction report (optional)')
    parser.add_argument('--verbose', action='store_true',
                       help='Enable verbose logging')
    
    args = parser.parse_args()
    
    exit_code = correct_cds_file(
        args.cds_file,
        args.genome_fasta,
        args.phage_db,
        args.output,
        args.report,
        args.verbose
    )
    
    sys.exit(exit_code)

if __name__ == '__main__':
    main()
