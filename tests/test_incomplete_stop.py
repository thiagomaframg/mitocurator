#!/usr/bin/env python3
"""Standalone test for truncated stop codons (T / TA completed by polyadenylation).

The case behind it: the COX2 of two fish samples. The reference
ends the gene in a T right before tRNA-Lys, with the GenBank note
that the TAA is completed by polyadenylation; the annotator read on 14 nt into
the tRNA to reach a full TAA; the local-consensus candidate stopped at the last
sense codon, without the T, and the gate refused it for "dropping the stop".

Criterion: a T or TA is recognised only when the frame before it is clean and
the next feature starts exactly there, on both strands; one base of gap, or an
in-frame stop, and it is not recognised. The candidate side picks up exactly
the bases between the window and the next RNA. gene_qc stops calling such a CDS
a length problem.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.gene_qc import summarize_features
from mitocurator.local_consensus import _incomplete_stop_to_rna
from mitocurator.utils import incomplete_stop

CODE = 2
SENSE = "ATG" + "GCC" * 30            # 93 nt, no stop
failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


def molecule(cds_nt, gap="", strand=1, trna_len=70):
    """CDS (+ gap) + tRNA on the plus strand; the mirror on the minus strand."""
    trna = "G" * trna_len
    body = "C" * 20 + cds_nt + gap + trna + "C" * 20
    cds = FeatureLocation(20, 20 + len(cds_nt), strand=1)
    t0 = 20 + len(cds_nt) + len(gap)
    trn = FeatureLocation(t0, t0 + trna_len, strand=1)
    if strand == -1:
        n = len(body)
        body = str(Seq(body).reverse_complement())
        cds = FeatureLocation(n - cds.end, n - cds.start, strand=-1)
        trn = FeatureLocation(n - trn.end, n - trn.start, strand=-1)
    rec = SeqRecord(Seq(body), id="m")
    f = SeqFeature(cds, type="CDS", qualifiers={"gene": ["COX2"]})
    rec.features = [f, SeqFeature(trn, type="tRNA", qualifiers={"product": ["tRNA-Lys"]})]
    return rec, f


for strand in (1, -1):
    tag = "+" if strand == 1 else "−"
    rec, f = molecule(SENSE + "T", strand=strand)
    check(f"T encostado no tRNA, fita {tag}", incomplete_stop(rec, f, CODE) == "T",
          incomplete_stop(rec, f, CODE))
    rec, f = molecule(SENSE + "TA", strand=strand)
    check(f"TA encostado no tRNA, fita {tag}", incomplete_stop(rec, f, CODE) == "TA",
          incomplete_stop(rec, f, CODE))

rec, f = molecule(SENSE + "T", gap="C")
check("one nt of slack before the tRNA: not a truncated stop", incomplete_stop(rec, f, CODE) is None,
      incomplete_stop(rec, f, CODE))
rec, f = molecule("ATG" + "GCC" * 10 + "TAA" + "GCC" * 19 + "T")
check("in-frame stop before the T: not a truncated stop", incomplete_stop(rec, f, CODE) is None,
      incomplete_stop(rec, f, CODE))
rec, f = molecule(SENSE + "C")
check("partial codon that is not T/TA: not a truncated stop", incomplete_stop(rec, f, CODE) is None,
      incomplete_stop(rec, f, CODE))

# Candidate side: the window ends at the last sense codon (as the consensus
# comes out), and what is left before the tRNA is the T.
for strand in (1, -1):
    rec, f = molecule(SENSE + "T", strand=strand)
    s0, e0 = int(f.location.start), int(f.location.end)
    win = (s0, e0 - 1) if strand == 1 else (s0 + 1, e0)
    got = _incomplete_stop_to_rna(rec, win[0], win[1], strand)
    check(f"candidate picks up the T between the window and the tRNA, strand {'+' if strand == 1 else '−'}",
          got == "T", got)
rec, f = molecule(SENSE + "T", gap="C")
got = _incomplete_stop_to_rna(rec, int(f.location.start), int(f.location.end) - 1, 1)
check("candidate: two bases before the tRNA that are not TA, nothing", got is None, got)

rec, f = molecule(SENSE + "T")
row = summarize_features(rec, CODE).iloc[0]
check("gene_qc: 94 nt with a truncated stop is OK, not PROBLEM",
      row["status"] == "OK" and row["terminal_stop"] == "incomplete (T)",
      (row["status"], row["terminal_stop"], row["decision_hint"]))

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
