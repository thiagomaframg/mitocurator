#!/usr/bin/env python3
"""Standalone test: _mafft_consensus lists the columns where the reads have two bases.

Reads of one gene, 30 of them: at one site 18 carry G and 12 carry A (60/40, the
V. berus ATP8 144 split), at another 15 G / 5 A / 5 C / 5 T (noise, no second
haplotype). Both columns stay N; only the first one is a two-base site, with its
position in the consensus and the base counts. A site whose majority passes maj_freq
(75/25) is listed too, with the base the consensus calls, which does not change; one
below 20% is not. A clean set of reads lists no site.
"""
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _mafft_consensus

rng = random.Random(3)
gene = "".join(rng.choice("ACGT") for _ in range(300))
SPLIT, NOISE = 100, 200
gene = gene[:SPLIT] + "G" + gene[SPLIT + 1:NOISE] + "G" + gene[NOISE + 1:]


def reads(split_alts, noise_alts):
    out = []
    for i in range(30):
        s = list(gene)
        s[SPLIT] = split_alts[i]
        s[NOISE] = noise_alts[i]
        out.append("".join(s))
    return out


fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


tmp = Path(tempfile.mkdtemp(prefix="hetero_"))
anchor = tmp / "anchor.fa"
anchor.write_text(f">anchor\n{gene}\n")

mixed = reads("G" * 18 + "A" * 12, "G" * 15 + "A" * 5 + "C" * 5 + "T" * 5)
cons, _cmd, _n, sites, _unsupported = _mafft_consensus(mixed, anchor, tmp, 2, 0.5, 0.70, 5, 500)
check("both columns are N", (cons[SPLIT], cons[NOISE]), ("N", "N"))
check("one two-base site", [s["consensus_pos"] for s in sites], [SPLIT])
check("its base counts", sites[0]["base_counts"] if sites else None, {"G": 18, "A": 12})

check("left as N", sites[0]["called"] if sites else None, "N")

major = reads("G" * 22 + "A" * 8, "G" * 25 + "A" * 5)
cons, _cmd, _n, sites, _unsupported = _mafft_consensus(major, anchor, tmp, 2, 0.5, 0.70, 5, 500)
check("majority of 73%: the consensus takes it", cons == gene, True)
check("and the site is listed, the 17% one is not", sites,
      [{"consensus_pos": SPLIT, "called": "G", "base_counts": {"G": 22, "A": 8}}])

clean = reads("G" * 30, "G" * 30)
cons, _cmd, _n, sites, _unsupported = _mafft_consensus(clean, anchor, tmp, 2, 0.5, 0.70, 5, 500)
check("clean reads: consensus is the gene", cons == gene, True)
check("clean reads: no site", sites, [])

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
