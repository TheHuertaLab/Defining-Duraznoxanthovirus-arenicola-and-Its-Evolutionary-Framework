#!/usr/bin/env python
import sys
from collections import defaultdict
import pandas as pd

tsv = sys.argv[1]      # cluster_res_cluster.tsv
phages = set(l.strip() for l in open(sys.argv[2]))  # phage_names.txt

cluster2members = defaultdict(set)
with open(tsv) as f:
    for line in f:
        rep, mem = line.strip().split('\t')
        phage = mem.split('|',1)[0]
        cluster2members[rep].add(phage)

rows = []
for rep in cluster2members:
    row = {p: 1 if p in cluster2members[rep] else 0 for p in phages}
    row['cluster'] = rep
    rows.append(row)

df = pd.DataFrame(rows).set_index('cluster')
df = df.sort_index(axis=1)               # optional: alphabetical phages
df.to_csv('presence_absence.csv')
print("Matrix written to presence_absence.csv  shape:", df.shape)
