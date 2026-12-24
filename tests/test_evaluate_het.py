#!/usr/bin/env python3
"""Standalone test: evaluate.het_masked_span accepts an N at an audited heteroplasmic site.

V has a 90-nt gene; the run applied a candidate with N at position 31 (G/A in the
reads) and the molecule carries that N. With V's G among the site's alleles the
masked span is found in the molecule, on either strand. A site whose alleles
do not include V's base, or an unapplied entry, masks nothing.
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "benchmark"))
from evaluate import het_masked_span, in_circular, rc

rng = random.Random(5)
fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


flank = "".join(rng.choice("ACGT") for _ in range(100))
gene = "".join(rng.choice("ACGT") for _ in range(90))
gene = gene[:30] + "G" + gene[31:]
for strand in (1, -1):
    coding = gene
    g_in_v = coding if strand == 1 else rc(coding)
    v = flank + g_in_v + flank
    s0, e0 = 100, 190
    cand = coding[:30] + "N" + coding[31:]
    mol = flank + (cand if strand == 1 else rc(cand)) + flank
    tag = "+" if strand == 1 else "-"

    def entry(counts, action="APPLIED"):
        return [{"action": action, "candidate": {"sequence_nt": cand},
                 "evidence": {"heteroplasmic_sites": [
                     {"candidate_pos": 31, "consensus_pos": 30, "base_counts": counts}]}}]

    span = v[s0:e0]
    check(f"strand {tag}: span not in molecule as is", in_circular(span, mol), False)
    masked, n = het_masked_span(span, s0, v, entry({"G": 18, "A": 12}))
    check(f"strand {tag}: one site masked", n, 1)
    check(f"strand {tag}: masked span in molecule", in_circular(masked, mol), True)
    alt = {"C": 18, "A": 12} if strand == 1 else {"C": 18, "T": 12}
    check(f"strand {tag}: V base not an allele", het_masked_span(span, s0, v, entry(alt))[1], 0)
    check(f"strand {tag}: not applied", het_masked_span(span, s0, v, entry({"G": 18, "A": 12}, "SUGGEST"))[1], 0)

# Logs with two_base_sites also list the sites the consensus called: only N is masked.
for called, want in (("N", 1), ("G", 0)):
    new = [{"action": "APPLIED", "candidate": {"sequence_nt": cand}, "evidence": {
        "two_base_sites": [{"candidate_pos": 31, "consensus_pos": 30, "called": called,
                            "base_counts": {"G": 18, "C": 12, "A": 1}}]}}]
    check(f"two_base_sites, called {called}", het_masked_span(span, s0, v, new)[1], want)

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
