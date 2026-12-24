#!/usr/bin/env python3
"""Standalone test: the scan for positions where the reads have two bases.

Read pairs over a 3 kb molecule, written straight to a BAM. Four positions:

- REAL: 30% of the molecules carry the second base, reads otherwise clean, on both
  strands: listed and reliable. In a CDS, where the change is Pro/Ser.
- STRAND: the second base on one strand only, in reads with many other differences
  (seen in a frog): listed as suspect, for both reasons.
- RARE: a second base in 10% of the molecules: not listed.
- LOWQ: a second base with quality 9 (seen in a frog): not listed.

Then a site inside a repeated stretch, the coordinates on a molecule cut elsewhere,
and what a candidate may write over an ambiguity code of the input, on both strands.
"""
import random
import sys
import tempfile
from pathlib import Path

import pysam
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator import report, two_base_sites
from mitocurator.two_base_sites import in_candidate, scan, site_id

fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got}" + ("" if ok else f" (want {want})"))
    if not ok:
        fails.append(label)


rng = random.Random(7)
N, READ, INSERT = 3000, 150, 350
REAL, STRAND, RARE, LOWQ = 600, 1200, 1800, 2400
seq = [rng.choice("ACGT") for _ in range(N)]
seq[REAL:REAL + 3] = "CCT"                      # Pro; TCT is Ser
seq[STRAND] = seq[RARE] = seq[LOWQ] = "T"
seq = "".join(seq)
CDS0 = REAL - 300
tmp = Path(tempfile.mkdtemp(prefix="twobase_"))


def write_bam(path, mol, edit):
    """Pairs at 60x; edit(pair number, strand, position, base) -> (base, quality)."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "molecule", "LN": len(mol)}]})
    out = []
    for k, start in enumerate(range(0, len(mol) - INSERT, 5)):
        for rev, r0 in ((False, start), (True, start + INSERT - READ)):
            called = [edit(k, rev, r0 + i, mol[r0 + i]) for i in range(READ)]
            a = pysam.AlignedSegment(header)
            a.query_name, a.reference_id, a.reference_start = f"p{k}", 0, r0
            a.query_sequence = "".join(b for b, _ in called)
            a.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + q) for _, q in called))
            a.cigartuples, a.mapping_quality = [(0, READ)], 60
            a.is_paired, a.is_reverse, a.is_read2 = True, rev, rev
            a.set_tag("NM", sum(b != mol[r0 + i] for i, (b, _) in enumerate(called)))
            out.append(a)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for a in sorted(out, key=lambda a: a.reference_start):
            bam.write(a)
    pysam.index(str(path))


def edit(k, rev, pos, base):
    if pos == REAL and k % 10 < 3:
        return "T", 37
    if not rev and k % 10 < 6 and abs(pos - STRAND) < 100 and (pos - STRAND) % 11 == 0:
        # a read full of differences, all on the forward strand
        return ("G" if pos == STRAND else "ACGT"[("ACGT".index(base) + 1 + k % 3) % 4]), 37
    if pos == RARE and k % 10 == 0:
        return "A", 37
    if pos == LOWQ and k % 10 < 4:
        return "A", 9
    return base, 37


def molecule(s):
    rec = SeqRecord(Seq(s), id="m")
    rec.features.append(SeqFeature(FeatureLocation(CDS0, CDS0 + 600, strand=1), type="CDS",
                                   qualifiers={"gene": ["ND1"]}))
    return rec


bam = tmp / "a.bam"
write_bam(bam, seq, edit)
sites, scanned, used = scan(bam, molecule(seq), 0, False, 5, 2)
at = {s["position"] - 1: s for s in sites}
check("RARE and LOWQ are not listed", [p in at for p in (REAL, RARE, LOWQ)], [True, False, False])
real = at[REAL]
check("REAL: bases", (real["input_base"], real["major_base"], real["minor_base"]), ("C", "C", "T"))
check("REAL: about 30%", 0.2 <= real["minor_fraction"] <= 0.4, True)
check("REAL: reliable", real["suspect"], [])
check("REAL: both strands", min(real["minor_strands"]) > 0, True)
check("REAL: residue", [(f["gene"], f["codon"], f["major_aa"], f["minor_aa"])
                        for f in real["features"]], [("ND1", 101, "P", "S")])
check("STRAND: suspect", at[STRAND]["suspect"], ["one_strand", "divergent_reads"])
check("most positions scanned", scanned > 0.9 * N, True)

check("every read used", used, 1.0)
two_base_sites.MAX_DEPTH = 40
part, _, used = scan(bam, molecule(seq), 0, False, 5, 2)
check("above MAX_DEPTH a subset is used", 0.5 < used < 0.8, True)
check("and it is the same in every run",
      part == scan(bam, molecule(seq), 0, False, 5, 2)[0], True)
total = [s["major_reads"] + s["minor_reads"] for s in part if s["position"] == REAL + 1]
check("with fewer reads", all(t < real["major_reads"] + real["minor_reads"] for t in total), True)
two_base_sites.MAX_DEPTH = 2000

# The same reads seen from a record whose origin is elsewhere: BAM coordinate x is
# (x + cut) % n of the record.
CUT = 1000
rotated = seq[-CUT:] + seq[:-CUT]
moved, _, _ = scan(bam, SeqRecord(Seq(rotated), id="m"), CUT, True, 5, 2)
check("cut molecule: position in the record",
      [rotated[s["position"] - 1] for s in moved if s["position"] - 1 == (REAL + CUT) % N], ["C"])

# A copy of the stretch around REAL elsewhere in the molecule.
copy = seq[:2000] + seq[REAL - 60:REAL + 60] + seq[2120:]
write_bam(bam, copy, edit)
sites, _, _ = scan(bam, molecule(copy), 0, False, 5, 2)
check("in a repeat: suspect", [s["suspect"] for s in sites if s["position"] == REAL + 1], [["repeat"]])

# What a candidate writes. The input has Y (C/T) at REAL; the candidate has C and is
# three bases longer upstream, so its own coordinates are shifted.
span0, span1 = REAL - 90, REAL + 90
coded = seq[:REAL] + "Y" + seq[REAL + 1:]
cand = coded[span0:span0 + 30] + "GAC" + seq[span0 + 30:span1]
j = REAL - span0 + 3


def write(input_seq, site, approved=(), c=cand):
    return in_candidate([site], input_seq[span0:span1], span0, c, set(approved))


site = {**real, "input_base": "Y"}
got, out = write(coded, site)
check("the code of the input stays", (out[j], out[:j] + "C" + out[j + 1:] == cand), ("Y", True))
check("and the site says what the candidate had",
      (got[0]["candidate_base"], got[0]["written_base"], site_id(got[0])), ("C", "Y", "601C"))
check("approved: the candidate's base", write(coded, site, ["601C"])[1] == cand, True)
check("approval of the other base does not count", write(coded, site, ["601T"])[1][j], "Y")
check("an N of the candidate does not replace the code",
      write(coded, site, [], cand[:j] + "N" + cand[j + 1:])[1][j], "Y")
check("suspect site: the candidate's base",
      write(coded, {**site, "suspect": ["one_strand"]})[1] == cand, True)
check("a plain base in the input: the candidate's", write(seq, real)[1] == cand, True)
check("an N in the input is repaired",
      write(seq[:REAL] + "N" + seq[REAL + 1:], {**real, "input_base": "N"})[1] == cand, True)

# The report: the site, its highlight and the box that approves it.
entry = {"evidence": {"sites": [site, at[STRAND]], "positions_scanned": scanned}}
page = report._two_base_html(entry, [{"gene": "ND1", "action": "SUGGEST",
                                      "evidence": {"molecule_two_base_sites": got}}], True)
check("report: box with the site id", 'value="601C" data-gene="ND1"' in page, True)
check("report: suspects are apart", page.index("601") < page.index("<details>") < page.index("1201"), True)
page = report._two_base_html(entry, [{"gene": "ND1", "action": "REJECTED_LOW_IDENTITY",
                                      "evidence": {"molecule_two_base_sites": got}}], True)
check("report: a refused candidate shows the site and no box",
      ("<b>601</b>" in page, "checkbox" in page), (True, False))

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
