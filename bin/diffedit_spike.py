#!/usr/bin/env python3
"""Plant a known editing change in real reads (diffedit_sim.nf, --spike_mode read).

At each planted site, every read that the pipeline's strand-aware pileup counts there (parse_pileup_stranded.pl:
forward libraries count + strand reads at reference-A sites and - strand reads at reference-T sites; reverse the
opposite; unstranded both) is changed independently with probability q: unedited -> edited (A->G, T->C) when
direction is +1, edited -> unedited when -1. Base qualities, alignments and flags are kept; the MD / NM tags of a
changed read are removed (they would be stale). Reads are visited in file order with one seeded generator, so the
output is reproducible.

Usage: diffedit_spike.py --bam in.bam --sites sites.tsv --libtype forward --seed 1 --out out.bam --log log.tsv
sites.tsv: chr, pos (1-based), ref (A/T), direction (+1/-1), q   (header line)
"""
import argparse
import bisect
import random
import sys

import pysam

p = argparse.ArgumentParser()
for k in ("bam", "sites", "libtype", "out", "log"):
    p.add_argument("--" + k, required=True)
p.add_argument("--seed", type=int, required=True)
a = p.parse_args()
if a.libtype not in ("forward", "reverse", "unstranded"):
    sys.exit("libtype must be forward, reverse or unstranded")

sites = {}
with open(a.sites) as f:
    next(f)
    for line in f:
        c, pos, ref, d, q = line.rstrip("\n").split("\t")[:5]
        sites.setdefault(c, {})[int(pos) - 1] = (ref.upper(), int(d), float(q))
starts = {c: sorted(v) for c, v in sites.items()}
FLIP = {("A", 1): ("A", "G"), ("A", -1): ("G", "A"), ("T", 1): ("T", "C"), ("T", -1): ("C", "T")}


def counted(ref, is_reverse):
    if a.libtype == "unstranded":
        return True
    plus_read = not is_reverse
    want_plus = (ref == "A") == (a.libtype == "forward")
    return plus_read == want_plus


rng = random.Random(a.seed)
stat = {}
with pysam.AlignmentFile(a.bam, "rb") as bi, pysam.AlignmentFile(a.out, "wb", template=bi) as bo:
    for r in bi:
        pl = starts.get(r.reference_name)
        if pl is None or r.is_unmapped or r.reference_end is None:
            bo.write(r)
            continue
        i = bisect.bisect_left(pl, r.reference_start)
        hits = []
        while i < len(pl) and pl[i] < r.reference_end:
            hits.append(pl[i])
            i += 1
        if not hits:
            bo.write(r)
            continue
        qmap = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
        seq = None
        for s in hits:
            ref, d, q = sites[r.reference_name][s]
            qp = qmap.get(s)
            if qp is None or not counted(ref, r.is_reverse):
                continue
            src, dst = FLIP[(ref, d)]
            key = (r.reference_name, s)
            st = stat.setdefault(key, [0, 0])
            base = (seq or r.query_sequence)[qp].upper()
            if base != src:
                continue
            st[0] += 1
            if rng.random() < q:
                if seq is None:
                    seq = list(r.query_sequence)
                seq[qp] = dst
                st[1] += 1
        if seq is not None:
            quals = r.query_qualities
            r.query_sequence = "".join(seq)
            r.query_qualities = quals
            for t in ("MD", "NM"):
                if r.has_tag(t):
                    r.set_tag(t, None)
        bo.write(r)

with open(a.log, "w") as f:
    f.write("chr\tpos\tn_eligible\tn_changed\n")
    for (c, s), (n, k) in sorted(stat.items()):
        f.write(f"{c}\t{s + 1}\t{n}\t{k}\n")
