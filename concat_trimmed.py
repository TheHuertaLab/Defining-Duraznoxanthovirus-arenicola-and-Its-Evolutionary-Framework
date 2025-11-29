#!/usr/bin/env python3
"""
concat_trimmed.py

Concatenate trimmed per-cluster FASTA alignments into a supermatrix and
write a partition file in IQ-TREE spp-like format (P1 = start-end).

Usage:
  python3 concat_trimmed.py --indir core_trim --out concatenated_trimmed.faa --part partitions_amass.txt

Assumes each fasta in indir has the same set of sequence headers (genome names)
and that headers are in the format >GENOME|seqid or >GENOME.
"""
import argparse
import os
from collections import OrderedDict


def read_fasta_map(path):
    # return OrderedDict of header->sequence in file
    seqs = OrderedDict()
    name = None
    buf = []
    with open(path) as fh:
        for L in fh:
            L = L.rstrip('\n')
            if L.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                name = L[1:].split()[0]
                buf = []
            else:
                buf.append(L)
        if name:
            seqs[name] = ''.join(buf)
    return seqs


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--indir', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--part', required=True)
    args = p.parse_args()

    files = sorted([os.path.join(args.indir,f) for f in os.listdir(args.indir) if f.endswith('.fa') or f.endswith('.fas') or f.endswith('.fasta')])
    if not files:
        print('No fasta files found in', args.indir); return

    genomes = None
    seqs_by_file = []
    lengths = []
    for f in files:
        seqmap = read_fasta_map(f)
        # normalize seqmap to genome-key -> sequence, where genome-key is the part left of the first '|'
        seqmap_by_genome = OrderedDict()
        for h, seq in seqmap.items():
            g = h.split('|', 1)[0]
            # if duplicate genome keys in this file, keep the first (shouldn't happen for single-rep fastas)
            if g not in seqmap_by_genome:
                seqmap_by_genome[g] = seq

        seqs_by_file.append((os.path.basename(f), seqmap_by_genome))
        lengths.append(next(iter(seqmap_by_genome.values())).__len__())
        if genomes is None:
            genomes = list(seqmap_by_genome.keys())
        else:
            if list(seqmap_by_genome.keys()) != genomes:
                print('Warning: genome order or headers differ between files. Attempting to align by genome keys (left of "|").')

    # build concatenated sequences per genome header
    # build concatenated sequences per genome-key (left of '|')
    concat = OrderedDict((g, []) for g in genomes)
    partitions = []
    pos = 1
    for fname, seqmap in seqs_by_file:
        L = None
        # determine length from first seq
        if seqmap:
            L = len(next(iter(seqmap.values())))
        if L is None:
            continue
        start = pos
        end = pos + L - 1
        partitions.append((fname, start, end))
        for g in genomes:
            s = seqmap.get(g)
            # seqmap already keyed by genome prefix, so direct lookup should work
            if s is None:
                s = '-' * L
            concat[g].append(s)
        pos = end + 1

    # write concatenated fasta
    with open(args.out, 'w') as fo:
        for g, blocks in concat.items():
            seq = ''.join(blocks)
            # write header as genome key only (left of '|') to ensure consistency
            fo.write(f">{g}\n")
            # wrap at 80
            for i in range(0, len(seq), 80): fo.write(seq[i:i+80] + '\n')

    # write partitions in simple tab format and IQ-TREE spp-like
    with open(args.part, 'w') as fp:
        for i, (name, start, end) in enumerate(partitions, start=1):
            fp.write(f"P{i} = {start}-{end}\n")

    print('Wrote', args.out, 'and partition', args.part)


if __name__ == '__main__':
    main()
