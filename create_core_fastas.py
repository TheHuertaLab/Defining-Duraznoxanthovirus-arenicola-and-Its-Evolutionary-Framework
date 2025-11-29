#!/usr/bin/env python3
"""
create_core_fastas.py

Create one FASTA per cluster in used_clusters.txt, selecting the longest sequence
per genome (single representative) from the mmseqs cluster map and combined FASTA.

Usage:
  python3 create_core_fastas.py \
    --cluster-map /path/to/cluster_res_cluster.tsv \
    --fasta /path/to/all_proteins_unique.faa \
    --used /path/to/used_clusters.txt \
    --outdir core_fasta

Outputs: core_fasta/<cluster>.fa containing one sequence per genome named <genome>|<seqid>
"""
import argparse
import os
from collections import defaultdict


def read_cluster_map(path):
    cmap = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split()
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
                name = L[1:].split()[0]
                buf = []
            else:
                buf.append(L)
        if name:
            seqs[name] = ''.join(buf)
    return seqs


def genome_from_seqid(seqid):
    for sep in ['|', '_', ':', '/']:
        if sep in seqid:
            return seqid.split(sep,1)[0]
    return seqid


def wrap(s, w=80):
    return '\n'.join(s[i:i+w] for i in range(0, len(s), w))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--cluster-map', required=True)
    p.add_argument('--fasta', required=True)
    p.add_argument('--used', required=True)
    p.add_argument('--outdir', required=True)
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cmap = read_cluster_map(args.cluster_map)
    seqs = read_fasta(args.fasta)

    with open(args.used) as fh:
        clusters = [l.strip() for l in fh if l.strip()]

    for rep in clusters:
        members = cmap.get(rep, [])
        bygen = defaultdict(list)
        for sid in members:
            g = genome_from_seqid(sid)
            bygen[g].append(sid)
        outpath = os.path.join(args.outdir, rep.replace('/','_') + '.fa')
        with open(outpath, 'w') as of:
            for g in sorted(bygen.keys()):
                best = None
                bestlen = -1
                for sid in bygen[g]:
                    s = seqs.get(sid)
                    if s and len(s) > bestlen:
                        bestlen = len(s); best = sid
                if best:
                    of.write(f">{g}|{best}\n")
                    of.write(wrap(seqs[best]) + '\n')
    print(f"Wrote {len(clusters)} per-cluster FASTAs to {args.outdir}")


if __name__ == '__main__':
    main()
