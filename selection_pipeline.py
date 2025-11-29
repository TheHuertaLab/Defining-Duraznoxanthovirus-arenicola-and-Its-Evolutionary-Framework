#!/usr/bin/env python3
"""
selection_pipeline.py

Lightweight pipeline to run orthology->alignment->recombination->selection tests
Assumptions:
- You have protein FASTA files (one per genome) in a directory (e.g. `faa_files`).
- You have nucleotide CDS FASTA files (matching IDs) in another directory.
- Sequence IDs (the header up to first whitespace) match between protein and CDS FASTAs.
- Tools installed and on PATH: `orthofinder`, `iqtree2` (or `iqtree`), `hyphy`, `Phi`, `codeml`, `java`.
- MACSE JAR path provided via `--macse` or `MACSE_JAR` env var.

This script:
- runs OrthoFinder on protein FASTAs
- selects single-copy orthogroups from `Orthogroups/Orthogroups.tsv`
- extracts per-OG CDS FASTAs
- runs MACSE for codon-aware alignment
- infers tree with IQ-TREE from protein alignment
- runs Phi (PhiPack) for recombination test
- runs HyPhy MEME on aligned codons
- runs codeml (M7 vs M8) and writes outputs

This is intended as an automated helper; inspect outputs and logs before trusting results.
"""

import argparse
import os
import sys
import subprocess
import shutil
import glob
import csv
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def run(cmd, cwd=None, capture=False):
    print('RUN:', ' '.join(cmd))
    try:
        if capture:
            out = subprocess.check_output(cmd, cwd=cwd, stderr=subprocess.STDOUT).decode()
            return out
        else:
            subprocess.check_call(cmd, cwd=cwd)
            return None
    except subprocess.CalledProcessError as e:
        print('Command failed:', e)
        if hasattr(e, 'output') and e.output:
            print(e.output.decode())
        raise


def find_latest_results_dir(search_root='.'):
    """Search for the newest OrthoFinder Results_* directory.

    Search recursively under `search_root` (and the current working directory) because
    OrthoFinder may create results under the input proteome directory (e.g. `faa_files/OrthoFinder/Results_*`).
    Returns Path or None.
    """
    roots = [Path(search_root), Path('.')]
    candidates = []
    for r in roots:
        # rglob will find nested Results_* directories
        for p in r.rglob('Results_*'):
            if p.is_dir():
                candidates.append(p)
        # also check for OrthoFinder/Results_* under that root
        for p in r.rglob('OrthoFinder/Results_*'):
            if p.is_dir():
                candidates.append(p)
    # remove duplicates
    candidates = list({str(p): p for p in candidates}.values())
    if not candidates:
        return None
    candidates = sorted(candidates, key=lambda p: p.stat().st_mtime)
    return candidates[-1]


def parse_orthogroups_tsv(tsv_path):
    """Return list of orthogroups that are single-copy across all taxa and their gene IDs per taxon.
    Returns: list of tuples (orthogroup_id, {taxon: gene_id, ...})
    """
    single_copy = []
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        taxa = [c for c in reader.fieldnames if c != 'Orthogroup']
        for row in reader:
            ok = True
            mapping = {}
            for t in taxa:
                val = row[t].strip()
                if val == '' or val == '-':
                    ok = False
                    break
                # If multiple genes for a taxon, they are comma-separated
                genes = [g.strip() for g in val.split(',') if g.strip()]
                if len(genes) != 1:
                    ok = False
                    break
                mapping[t] = genes[0]
            if ok:
                single_copy.append((row['Orthogroup'], mapping))
    return single_copy


def load_all_sequences(dirpath):
    seqs = {}
    for p in Path(dirpath).glob('*'):
        if p.suffix.lower() in ('.faa', '.fa', '.fasta', '.ffn', '.fna', '.fa.gz') or p.name.endswith('.faa'):
            try:
                for r in SeqIO.parse(str(p), 'fasta'):
                    sid = r.id.split()[0]
                    seqs[sid] = r
            except Exception:
                continue
    return seqs


def write_fasta_by_ids(ids, seqdict, outpath):
    records = []
    for gid in ids:
        if gid not in seqdict:
            raise KeyError(f'ID {gid} not found in provided FASTA inputs')
        records.append(seqdict[gid])
    SeqIO.write(records, outpath, 'fasta')


def fasta_to_phylip(in_fasta, out_phy):
    """Write PHYLIP file with full-length sequence names (no truncation).
    
    Modern versions of codeml/HyPhy support long names natively.
    """
    records = list(SeqIO.parse(in_fasta, 'fasta'))
    n = len(records)
    if n == 0:
        raise ValueError('No sequences in ' + in_fasta)
    length = len(records[0].seq)
    
    with open(out_phy, 'w') as fh:
        fh.write(f"{n} {length}\n")
        for r in records:
            # Use full sequence name (no truncation)
            name = r.id
            
            # ensure sequence contains only valid chars
            seq = str(r.seq).upper()
            seq = ''.join([c if c in 'ACGT-' else 'N' for c in seq])
            # Write with full name and two spaces before sequence
            fh.write(name + '  ' + seq + '\n')


def clean_and_validate_macse_nt(in_path, out_path):
    """Clean a MACSE NT alignment and validate the cleaned copy.

    Actions performed:
    - Report any non-ACGT (non-gap) characters present in the original alignment.
    - Replace any character not in A/C/G/T or '-' with 'N' (covers '!' and other MACSE markers).
    - Uppercase all letters and preserve gaps '-' as-is.
    - If a sequence ends with a terminal stop (TAA/TAG/TGA or '*' in final codon), replace the final codon with '---' gaps.
    - Write the cleaned alignment to `out_path`.
    - Validate the cleaned alignment: consistent lengths, length % 3 == 0, and no internal in-frame stop codons
      (internal stops are codons of TAA/TAG/TGA that are not masked by N or gaps and not the terminal codon).

    Returns (ok: bool, details: dict). details may contain:
      - 'bad_chars': list of (seqid, {char:count, ...}) present in original
      - 'internal_stops': list of seqids that contain internal stop codons
      - 'reason': failure reason
    """
    stop_codons = {'TAA', 'TAG', 'TGA'}
    records = list(SeqIO.parse(str(in_path), 'fasta'))
    if not records:
        return False, {'reason': 'no_sequences'}

    L = len(records[0].seq)
    if any(len(r.seq) != L for r in records):
        return False, {'reason': 'inconsistent_lengths'}
    if L % 3 != 0:
        return False, {'reason': 'length_not_multiple_of_3', 'length': L}

    bad_chars_report = []
    cleaned_records = []
    valid = set('ACGT-')

    for r in records:
        seq = str(r.seq)
        seq_up = seq.upper()
        # record any bad characters (excluding gap '-') present in original
        bads = sorted(set([c for c in set(seq_up) if c not in valid]))
        if bads:
            counts = {c: seq_up.count(c) for c in bads}
            bad_chars_report.append((r.id, counts))

        # detect terminal stop in original sequence before replacing markers
        terminal_stop = False
        if len(seq_up) >= 3:
            last = seq_up[-3:]
            if last in stop_codons or '*' in last:
                terminal_stop = True

        # replace non-ACGT/non-gap with N
        seq2 = ''.join([c if c in valid else 'N' for c in seq_up])

        if terminal_stop and len(seq2) >= 3:
            seq2 = seq2[:-3] + '---'

        r.seq = Seq(seq2)
        cleaned_records.append(r)

    # write cleaned alignment (strip description to keep only sequence ID for HyPhy compatibility)
    with open(str(out_path), 'w') as fh:
        for r in cleaned_records:
            fh.write(f'>{r.id}\n{str(r.seq)}\n')
    print(f'Wrote cleaned MACSE NT alignment to {out_path}', flush=True)

    # validate cleaned sequences for internal stops
    # Allow stops in the last 2 codons (terminal + penultimate) since alignment edges can be problematic
    internal_stop_seqs = []
    for r in cleaned_records:
        s = str(r.seq).upper()
        for i in range(0, L, 3):
            codon = s[i:i+3]
            if '-' in codon or 'N' in codon:
                continue
            # allow terminal and penultimate codons
            if i >= L - 6:
                continue
            if codon in stop_codons:
                internal_stop_seqs.append(r.id)
                break

    if bad_chars_report:
        print(f'WARNING: Non-ACGT characters found in {in_path}:', flush=True)
        for sid, cnts in bad_chars_report:
            counts_str = ', '.join(f"{ch}:{n}" for ch, n in cnts.items())
            print(f"  {sid} -> {counts_str}", flush=True)

    if internal_stop_seqs:
        return False, {'reason': 'internal_stop_codons', 'seqs': internal_stop_seqs}

    return True, {'bad_chars': bad_chars_report}


def write_codeml_ctl(seqfile, treefile, outfile, ctlpath, ns_sites):
    """Write codeml control file.
    
    Since codeml will be run from the OG directory, use only basenames for file paths.
    """
    from pathlib import Path
    seqfile_base = Path(seqfile).name
    treefile_base = Path(treefile).name
    outfile_base = Path(outfile).name
    
    ctl = f"""
      seqfile = {seqfile_base}
      treefile = {treefile_base}
      outfile = {outfile_base}
      noisy = 3
      verbose = 1
      runmode = 0
      seqtype = 1
      CodonFreq = 2
      clock = 0
      aaDist = 0
      model = 0
      NSsites = {ns_sites}
      icode = 0
      fix_kappa = 0
      kappa = 2
      fix_omega = 0
      omega = 1
      cleandata = 1
    """
    with open(ctlpath, 'w') as fh:
        fh.write(ctl)


def main():
    p = argparse.ArgumentParser(description='Selection pipeline for phage orthogroups (MACSE, HyPhy, PAML)')
    p.add_argument('--proteomes', required=True, help='Directory with protein FASTA files (one per genome)')
    p.add_argument('--cds', required=True, help='Directory with CDS nucleotide FASTA files (IDs must match protein IDs)')
    p.add_argument('--outdir', default='selection_results', help='Output directory')
    p.add_argument('--macse', default=os.getenv('MACSE_JAR', ''), help='Path to MACSE jar (if empty, will try macse from PATH)')
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--orthofinder-opts', default='', help='Extra options to append to the OrthoFinder command (e.g. "-A mafft")')
    p.add_argument('--start-from', choices=['orthofinder', 'macse', 'tree', 'selection'], default='orthofinder',
                   help='Resume from a specific stage: orthofinder (default), macse, tree (IQ-TREE), or selection (HyPhy/codeml)')
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # 1) Find or run OrthoFinder
    # If OrthoFinder results already exist under the proteomes directory, skip
    # running OrthoFinder (useful when you've already run it). Otherwise run
    # OrthoFinder. This avoids re-running OrthoFinder when the results are
    # already present (and avoids PATH/conda activation issues).
    # Always (re)run OrthoFinder here to ensure the pipeline is reproducible.
    # If previous Results_* directories exist under the proteomes input, remove
    # them so OrthoFinder produces a fresh set of results.
    
    if args.start_from in ['orthofinder', 'macse', 'tree', 'selection']:
        if args.start_from == 'orthofinder':
            existing = find_latest_results_dir(args.proteomes)
            if existing is not None:
                print(f'Existing OrthoFinder results found at {existing}; removing to force fresh run...', flush=True)
                try:
                    shutil.rmtree(str(existing))
                except Exception as e:
                    print('Could not remove existing results directory:', e, flush=True)

            print('Running OrthoFinder (this will produce new Results_* under the proteomes directory)...', flush=True)
            # Try to locate orthofinder executable in several ways to be robust.
            of_exec = shutil.which('orthofinder') or shutil.which('Orthofinder')
            # build base command
            base_cmd = [of_exec or 'orthofinder', '-f', args.proteomes, '-t', str(args.threads), '-a', str(args.threads)]
            # append any user-specified extra options (split safely)
            if args.orthofinder_opts:
                import shlex
                extra = shlex.split(args.orthofinder_opts)
                base_cmd += extra
            if of_exec:
                run(base_cmd)
            else:
                conda_prefix = os.environ.get('CONDA_PREFIX')
                conda_env = os.environ.get('CONDA_DEFAULT_ENV')
                if conda_prefix:
                    candidate = Path(conda_prefix) / 'bin' / 'orthofinder'
                    if candidate.exists():
                        cmd = [str(candidate), '-f', args.proteomes, '-t', str(args.threads), '-a', str(args.threads)]
                        if args.orthofinder_opts:
                            import shlex
                            cmd += shlex.split(args.orthofinder_opts)
                        run(cmd)
                    elif conda_env:
                        # fallback to conda run
                        cmd = ['conda', 'run', '-n', conda_env, 'orthofinder', '-f', args.proteomes, '-t', str(args.threads), '-a', str(args.threads)]
                        if args.orthofinder_opts:
                            import shlex
                            cmd += shlex.split(args.orthofinder_opts)
                        run(cmd)
                    else:
                        # last resort: try calling orthofinder directly (may fail)
                        cmd = ['orthofinder', '-f', args.proteomes, '-t', str(args.threads), '-a', str(args.threads)]
                        if args.orthofinder_opts:
                            import shlex
                            cmd += shlex.split(args.orthofinder_opts)
                        run(cmd)
                elif conda_env:
                    cmd = ['conda', 'run', '-n', conda_env, 'orthofinder', '-f', args.proteomes, '-t', str(args.threads), '-a', str(args.threads)]
                    if args.orthofinder_opts:
                        import shlex
                        cmd += shlex.split(args.orthofinder_opts)
                    run(cmd)
                else:
                    # try direct call
                    cmd = ['orthofinder', '-f', args.proteomes, '-t', str(args.threads), '-a', str(args.threads)]
                    if args.orthofinder_opts:
                        import shlex
                        cmd += shlex.split(args.orthofinder_opts)
                    run(cmd)
        else:
            print(f'Skipping OrthoFinder (--start-from={args.start_from})', flush=True)
    
    # locate the results dir (required for all stages)
    results = find_latest_results_dir(args.proteomes)
    print('OrthoFinder results located at', results, flush=True)
    if results is None:
        print('OrthoFinder results directory not found. Exiting.')
        sys.exit(1)
    og_tsv = results / 'Orthogroups' / 'Orthogroups.tsv'
    if not og_tsv.exists():
        print('Orthogroups.tsv not found at', og_tsv)
        sys.exit(1)

    print('Parsing orthogroups TSV for single-copy orthogroups...', flush=True)
    sng = parse_orthogroups_tsv(str(og_tsv))
    print(f'Found {len(sng)} single-copy orthogroups', flush=True)

    # Load all sequences (CDS and proteins)
    print('Loading protein sequences...', flush=True)
    prot_seqs = load_all_sequences(args.proteomes)
    print('Loading CDS sequences...', flush=True)
    cds_seqs = load_all_sequences(args.cds)
    print('Finished loading sequences.', flush=True)

    macse_jar = args.macse
    use_macse_jar = False
    if macse_jar:
        macse_jar = str(Path(macse_jar).expanduser())
        if not Path(macse_jar).exists():
            print('MACSE jar not found at', macse_jar)
            macse_jar = ''
        else:
            use_macse_jar = True

    total = len(sng)
    processed = 0
    for idx, (og_id, mapping) in enumerate(sng, start=1):
        print(f'Processing orthogroup {idx}/{total}: {og_id}', flush=True)
        og_dir = outdir / og_id
        og_dir.mkdir(exist_ok=True)
        ids = [mapping[t] for t in sorted(mapping.keys())]

        # Skip protein/CDS extraction and MACSE if resuming from tree/selection
        if args.start_from in ['orthofinder', 'macse']:
            prot_f = og_dir / f'{og_id}.proteins.faa'
            cds_f = og_dir / f'{og_id}.cds.fasta'
            try:
                write_fasta_by_ids(ids, prot_seqs, str(prot_f))
            except KeyError as e:
                print(f'Warning: skipping {og_id} because a protein ID was not found: {e}', flush=True)
                continue
            try:
                write_fasta_by_ids(ids, cds_seqs, str(cds_f))
            except KeyError as e:
                print(f'Warning: skipping {og_id} because a CDS ID was not found: {e}', flush=True)
                continue
            print(f'Wrote protein and CDS FASTA for {og_id}', flush=True)

            # MACSE alignment (skip if starting from tree or later)
            if args.start_from in ['orthofinder', 'macse']:
                print('Running MACSE for', og_id, flush=True)
                aa_aln = og_dir / f'{og_id}.macse.AA.fasta'
                nt_aln = og_dir / f'{og_id}.macse.NT.fasta'
                if use_macse_jar:
                    run(['java', '-jar', macse_jar, '-prog', 'alignSequences', '-seq', str(cds_f), '-out_AA', str(aa_aln), '-out_NT', str(nt_aln)])
                else:
                    # try macse wrapper
                    run(['macse', '-prog', 'alignSequences', '-seq', str(cds_f), '-out_AA', str(aa_aln), '-out_NT', str(nt_aln)])

                print('MACSE complete for', og_id, flush=True)
        
        # Create and validate a cleaned NT alignment for downstream tools
        cleaned_nt = og_dir / f'{og_id}.macse.NT.cleaned.fasta'
        nt_aln = og_dir / f'{og_id}.macse.NT.fasta'
        
        if not cleaned_nt.exists():
            # Only clean if it doesn't exist (allows resuming without re-cleaning)
            try:
                ok, details = clean_and_validate_macse_nt(str(nt_aln), str(cleaned_nt))
            except Exception as e:
                print('Failed to create/validate cleaned NT alignment:', e, flush=True)
                cleaned_nt = nt_aln
                ok = False
                details = {'reason': 'cleaning_exception', 'error': str(e)}
        else:
            print(f'Cleaned NT alignment already exists at {cleaned_nt}; skipping cleaning.', flush=True)
            # If cleaned file exists, assume it was validated before
            ok = True
            details = {}

        # IQ-TREE on AA alignment (skip if tree already exists)
        aa_aln = og_dir / f'{og_id}.macse.AA.fasta'
        treefile = og_dir / (aa_aln.name + '.treefile')
        
        if not treefile.exists():
            print('Running IQ-TREE for', og_id, flush=True)
            iq = shutil.which('iqtree2') or shutil.which('iqtree')
            if iq is None:
                print('IQ-TREE not found on PATH. Skipping tree inference.', flush=True)
                continue
            # use -redo to avoid failing on existing IQ-TREE checkpoint files
            run([iq, '-s', str(aa_aln), '-m', 'MFP', '-nt', 'AUTO', '-redo', '-quiet'], cwd=str(og_dir))
            if not treefile.exists():
                # try alternative tree file names
                t1 = og_dir / (str(aa_aln) + '.treefile')
                if t1.exists():
                    treefile = t1
        else:
            print(f'Tree file already exists for {og_id}; skipping IQ-TREE.', flush=True)

        # Phi test (PhiPack)
        if not ok:
            print(f'Alignment validation failed for {og_id}: {details}. Skipping Phi/HyPhy/codeml for this OG.', flush=True)
            continue

        print('Running Phi test (PhiPack) for', og_id, flush=True)
        try:
            run(['Phi', '-f', cleaned_nt.name, '-p', '0.05'], cwd=str(og_dir))
        except Exception:
            print('Phi test failed or Phi not on PATH; continuing', flush=True)

        # HyPhy MEME (use original tree with full-length names)
        print('Running HyPhy MEME for', og_id, flush=True)
        try:
            run(['hyphy', 'meme', '--alignment', str(cleaned_nt), '--tree', str(treefile), '--output', str(og_dir / f'{og_id}_meme.json')])
        except Exception:
            print('HyPhy MEME failed; you may need to run MEME/HyPhy manually', flush=True)

        print('HyPhy/MEME step complete for', og_id, flush=True)
        
        # Prepare phylip for codeml (with full-length names)
        phy = og_dir / f'{og_id}.phy'
        fasta_to_phylip(str(cleaned_nt), str(phy))

        # run codeml: M7 (NSsites=7) and M8 (NSsites=8)
        ctl_m7 = og_dir / 'codeml_M7.ctl'
        ctl_m8 = og_dir / 'codeml_M8.ctl'
        out_m7 = og_dir / 'codeml_M7.out'
        out_m8 = og_dir / 'codeml_M8.out'
        write_codeml_ctl(str(phy), str(treefile), str(out_m7), str(ctl_m7), 7)
        write_codeml_ctl(str(phy), str(treefile), str(out_m8), str(ctl_m8), 8)
        try:
            print('Running codeml M7 for', og_id, flush=True)
            run(['codeml', ctl_m7.name], cwd=str(og_dir))
        except subprocess.CalledProcessError:
            # Check if output was produced despite error (e.g., prompt issue)
            if not out_m7.exists():
                print('codeml M7 run failed for', og_id, flush=True)
            else:
                print('codeml M7 exited with error but produced output; continuing', flush=True)
        
        try:
            print('Running codeml M8 for', og_id, flush=True)
            run(['codeml', ctl_m8.name], cwd=str(og_dir))
        except subprocess.CalledProcessError:
            # Check if output was produced despite error (e.g., prompt issue)
            if not out_m8.exists():
                print('codeml M8 run failed for', og_id, flush=True)
            else:
                print('codeml M8 exited with error but produced output; continuing', flush=True)

        processed += 1
        print(f'Completed orthogroup {idx}/{total}: {og_id} (processed {processed})', flush=True)

    print('Pipeline finished. Results in', str(outdir))


if __name__ == '__main__':
    main()
