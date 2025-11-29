#!/usr/bin/env python3
"""
concat_core_from_mmseqs.py

Create a concatenated alignment-ready FASTA of core (100% present) protein clusters
using MMseqs2 cluster mapping (cluster_res_cluster.tsv) and the combined protein
FASTA (`all_proteins_unique.faa`).

Behavior:
- Reads `cluster_map` (tab-separated: rep_seqid \t member_seqid) and groups by rep_seqid
- Infers genome name from sequence ids by splitting on the first of: '|', '_', ':'
- Identifies clusters present in all genomes (strict core)
- For each core cluster, groups member sequences by genome. If genomes have >1 member:
  - If all genomes have the same copy-number for that cluster, create numbered "slots"
    and assign the sorted-member list positions to slots so each genome contributes one
    sequence to each slot (heuristic ordering).
  - Otherwise, pick sequences per genome in sorted order and pad missing slots with gaps.
- Computes slot lengths (max length among members assigned to that slot) and pads/truncates
  sequences so each slot contributes equal-length block to the concatenation.
- Writes `concatenated_core_proteins.faa`, `partitions.txt`, `cluster_slot_lengths.tsv`,
  and `missing_report.tsv` in the output directory.

Usage:
  python3 concat_core_from_mmseqs.py \
    --cluster-map /path/to/cluster_res_cluster.tsv \
    --fasta /path/to/all_proteins_unique.faa \
    --outdir ./pan_genome

"""
import argparse
from collections import defaultdict, OrderedDict
import os
import sys


def read_cluster_map(path):
    """Return dict: rep -> list of members (including rep if present)."""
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
    p.add_argument('--min-copy-consensus', type=int, default=0,
                   help='If >0, require clusters to have at least this copy-number across genomes to treat as multi-copy consensus')
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cmap = read_cluster_map(args.cluster_map)
    print(f"Read {len(cmap)} clusters from {args.cluster_map}")
    seqs = read_fasta(args.fasta)
    print(f"Read {len(seqs)} sequences from {args.fasta}")

    # infer genomes set
    genomes = set()
    for rep, members in cmap.items():
        for sid in members:
            genomes.add(genome_from_seqid(sid))
    genomes = sorted(genomes)
    ngen = len(genomes)
    print(f"Inferred {ngen} genomes (example up to 10): {genomes[:10]}")

    # find strict core clusters (present in all genomes)
    core_reps = []
    for rep, members in cmap.items():
        present_genomes = set(genome_from_seqid(s) for s in members)
        if len(present_genomes) == ngen:
            core_reps.append(rep)

    core_reps = sorted(core_reps)
    print(f"Found {len(core_reps)} strict core clusters (present in all genomes)")

    # For each core rep, group members by genome
    cluster_slots = OrderedDict()  # rep -> list of slots; each slot is dict genome->seqid or None
    slot_lengths = OrderedDict()
    missing = []

    for rep in core_reps:
        members = cmap.get(rep, [])
        bygen = defaultdict(list)
        for sid in members:
            g = genome_from_seqid(sid)
            bygen[g].append(sid)
        # normalize: sort seqids per genome for deterministic behaviour
        for g in bygen:
            bygen[g].sort()
        copy_counts = [len(bygen.get(g, [])) for g in genomes]
        max_copy = max(copy_counts)

        # If every genome has the same copy number >1, we'll create that many slots
        slots = []
        for slot_idx in range(max_copy):
            this_slot = {}
            for g in genomes:
                sids = bygen.get(g, [])
                if slot_idx < len(sids):
                    this_slot[g] = sids[slot_idx]
                else:
                    this_slot[g] = None
                    missing.append((rep, slot_idx+1, g))
            slots.append(this_slot)

        # compute slot lengths (max seq length among assigned seqs)
        lengths = []
        for sidx, slot in enumerate(slots, start=1):
            L = 0
            for g, sid in slot.items():
                if sid and sid in seqs:
                    L = max(L, len(seqs[sid]))
            if L == 0:
                # fallback small slot to avoid zero-length
                L = 1
            lengths.append(L)

        cluster_slots[rep] = slots
        slot_lengths[rep] = lengths

    # Now build concatenated sequences per genome
    concat = {g: [] for g in genomes}
    partitions = []  # tuples (slot_name, start, end)
    pos = 1
    for rep in core_reps:
        lengths = slot_lengths[rep]
        slots = cluster_slots[rep]
        for i, L in enumerate(lengths):
            slot_name = f"{rep}__slot{i+1}" if len(lengths) > 1 else rep
            start = pos
            end = pos + L - 1
            partitions.append((slot_name, start, end))
            # for each genome, append sequence or gaps
            for g in genomes:
                sid = slots[i].get(g)
                if sid and sid in seqs:
                    s = seqs[sid]
                    if len(s) < L:
                        s = s + ('-' * (L - len(s)))
                    elif len(s) > L:
                        s = s[:L]
                    concat[g].append(s)
                else:
                    concat[g].append('-' * L)
            pos = end + 1

    # write concatenated fasta
    out_fa = os.path.join(args.outdir, 'concatenated_core_proteins.faa')
    with open(out_fa, 'w') as fo:
        for g in genomes:
            seq = ''.join(concat[g])
            fo.write(f">{g}\n")
            fo.write(wrap(seq) + '\n')

    # write partitions
    part_file = os.path.join(args.outdir, 'partitions.txt')
    with open(part_file, 'w') as fp:
        for name, start, end in partitions:
            fp.write(f"{name}\t{start}\t{end}\n")

    # slot lengths
    with open(os.path.join(args.outdir, 'cluster_slot_lengths.tsv'), 'w') as sl:
        for rep, lengths in slot_lengths.items():
            sl.write(rep + '\t' + ','.join(str(x) for x in lengths) + '\n')

    # missing report
    with open(os.path.join(args.outdir, 'missing_report.tsv'), 'w') as fm:
        for rep, slotnum, g in missing:
            fm.write(f"{rep}\t{slotnum}\t{g}\n")

    print(f"Wrote concatenated FASTA: {out_fa}")
    print(f"Wrote partitions: {part_file}")
    print(f"Wrote {len(missing)} missing-records to missing_report.tsv")


if __name__ == '__main__':
    main()
