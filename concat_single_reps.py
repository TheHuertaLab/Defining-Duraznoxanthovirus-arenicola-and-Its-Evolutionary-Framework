#!/usr/bin/env python3
"""
concat_single_reps.py

Select a single representative sequence per genome for each core cluster
(longest sequence if multiple), then concatenate those representatives in a
consistent cluster order to produce a concatenated FASTA and partition file.

Inputs:
 - cluster_map: mmseqs cluster mapping (tab: rep_seqid \t member_seqid)
 - fasta: combined proteins FASTA (seq ids must match member_seqid)
 - outdir: output directory

Outputs:
 - concatenated_single_reps.faa  (one record per genome)
 - partitions_single_reps.txt    (cluster start-end positions)
 - used_clusters.txt             (clusters used, in order)

This script keeps clusters that are present in ALL genomes (strict core). For
each cluster, if a genome has multiple member sequences, the script picks the
longest sequence for that genome.

"""
import argparse
from collections import defaultdict, OrderedDict
import os


def read_cluster_map(path):
    cmap = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            rep, mem = parts[0], parts[1]
            cmap[rep].append(mem)
    return cmap


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    with open(path) as fh:
        for L in fh:
            L = L.rstrip('\n')
            if L.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                hdr = L[1:].split()[0]
                name = hdr
                buf = []
            else:
                buf.append(L)
        if name:
            seqs[name] = ''.join(buf)
    return seqs


def genome_from_seqid(seqid):
    for sep in ['|', '_', ':', '/']:
        if sep in seqid:
            return seqid.split(sep, 1)[0]
    return seqid


def wrap(seq, width=80):
    return '\n'.join(seq[i:i+width] for i in range(0, len(seq), width))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--cluster-map', required=True)
    p.add_argument('--fasta', required=True)
    p.add_argument('--outdir', required=True)
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cmap = read_cluster_map(args.cluster_map)
    seqs = read_fasta(args.fasta)

    # infer genomes
    genomes = set()
    for members in cmap.values():
        for sid in members:
            genomes.add(genome_from_seqid(sid))
    genomes = sorted(genomes)
    ngen = len(genomes)

    # find clusters present in all genomes (strict core)
    core = []
    for rep, members in cmap.items():
        present = set(genome_from_seqid(s) for s in members)
        if len(present) == ngen:
            core.append(rep)
    core = sorted(core)

    # build concatenation: for each cluster, pick one seq per genome (longest)
    concatenated = {g: [] for g in genomes}
    partitions = []
    pos = 1
    used_clusters = []

    for rep in core:
        used_clusters.append(rep)
        # group by genome
        bygen = defaultdict(list)
        for sid in cmap.get(rep, []):
            g = genome_from_seqid(sid)
            bygen[g].append(sid)
        # pick representative per genome (longest seq)
        chosen = {}
        maxlen = 0
        for g in genomes:
            sids = bygen.get(g, [])
            best = None
            bestlen = -1
            for sid in sids:
                seq = seqs.get(sid)
                if seq is None:
                    continue
                if len(seq) > bestlen:
                    bestlen = len(seq)
                    best = sid
            if best:
                chosen[g] = best
                if bestlen > maxlen:
                    maxlen = bestlen
            else:
                # shouldn't happen for strict core, but guard
                chosen[g] = None
        if maxlen == 0:
            maxlen = 1
        # append padded sequences
        start = pos
        end = pos + maxlen - 1
        partitions.append((rep, start, end))
        for g in genomes:
            sid = chosen.get(g)
            if sid and sid in seqs:
                s = seqs[sid]
                if len(s) < maxlen:
                    s = s + ('-' * (maxlen - len(s)))
                elif len(s) > maxlen:
                    s = s[:maxlen]
                concatenated[g].append(s)
            else:
                concatenated[g].append('-' * maxlen)
        pos = end + 1

    # write outputs
    out_fa = os.path.join(args.outdir, 'concatenated_single_reps.faa')
    with open(out_fa, 'w') as fo:
        for g in genomes:
            seq = ''.join(concatenated[g])
            fo.write(f">{g}\n")
            fo.write(wrap(seq) + '\n')

    part_file = os.path.join(args.outdir, 'partitions_single_reps.txt')
    with open(part_file, 'w') as fp:
        for rep, start, end in partitions:
            fp.write(f"{rep}\t{start}\t{end}\n")

    with open(os.path.join(args.outdir, 'used_clusters.txt'), 'w') as uc:
        for rep in used_clusters:
            uc.write(rep + '\n')

    print(f"Wrote {out_fa} with {len(used_clusters)} clusters and {len(genomes)} genomes")


if __name__ == '__main__':
    main()
