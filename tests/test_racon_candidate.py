#!/usr/bin/env python3
"""Standalone test for local_consensus.consensus_candidate (the racon second candidate).

Synthetic circular molecule, three genes, reads from the true molecule at 60x:

  GA — one base turned into a stop in the assembly: flagged (INTERNAL_STOP).
  GB — one base changed to another sense codon: nothing flags it, the reads path
       never looks at it. Only the consensus disagrees with the annotation.
  GC — intact.

What has to hold, case by case (the reads attempt is switched off with
_extract_reads_from_bam returning no reads where the case says "no reads path"):

  off            no reads path: GA stays SKIPPED, nothing else happens, no racon
                 directory, no racon in the tool versions.
  rescue         no reads path: GA is repaired by the racon candidate (APPLIED, with
                 candidate_source racon_consensus and primary_action recorded); GB,
                 not flagged, is left alone.
  rescue_detect  no reads path: GA and GB are both repaired, GB entered through
                 CONSENSUS_DIFF; GC has no entry at all.
  rescue_detect  reads path on: GA is repaired by the reads and never reaches racon
                 (no entry from it); GB is repaired by racon.

The reads check of a racon candidate:

  every APPLIED racon candidate records read_support, with more than half of the
  reads at each site for it, and the BAM it used is removed.
  Ties count against: 1 read for the candidate, none for the molecule and 60 ties
  is refused; 31 of 61 is accepted.
  A consensus that fixes GB and also gets another codon of GB wrong (a missense,
  so the gates let it through) is refused, REJECTED_READS_DISAGREE: the reads are
  with the candidate at the first site and with the molecule at the second.
  _difference_sites and _infix_distance on their own.

Plus: an unknown consensus_candidate raises, a missing racon raises, and
_racon_segment gives the stretch of a circular molecule across the origin.

Criterion: every check below prints OK. Needs racon, minimap2, mafft, tblastn on PATH.
"""
import random
import shutil
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator import local_consensus as lc

CODE = 5
STOPS = {"TAA", "TAG"}
SPACER, READ_LEN, COVER, ERR = 400, 1200, 60, 0.001


def random_cds(n_nt, rng):
    codons = ["ATG"]
    while len(codons) < n_nt // 3 - 1:
        c = "".join(rng.choice("ACGT") for _ in range(3))
        if c not in STOPS:
            codons.append(c)
    return "".join(codons) + "TAA"


def build(rng):
    parts, coords, pos = [], {}, 0
    for gene, n in (("GA", 600), ("GB", 660), ("GC", 570)):
        parts.append("".join(rng.choice("AT") for _ in range(SPACER))); pos += SPACER
        cds = random_cds(n, rng)
        coords[gene] = (pos, pos + len(cds))
        parts.append(cds); pos += len(cds)
    parts.append("".join(rng.choice("AT") for _ in range(SPACER)))
    return "".join(parts), coords


def write_gb(path, seq, coords, name):
    rec = SeqRecord(Seq(seq), id=name, name=name, description=name,
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for gene, (a, b) in coords.items():
        rec.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type="CDS",
                                       qualifiers={"gene": [gene]}))
    SeqIO.write(rec, str(path), "genbank")


def write_reads(source, path, rng):
    with open(path, "w") as fh:
        for i in range(int(COVER * len(source) / READ_LEN)):
            start = rng.randint(-READ_LEN + 300, len(source) - 300)
            s = list(source[max(0, start):min(len(source), start + READ_LEN)])
            for j in range(len(s)):
                if rng.random() < ERR:
                    s[j] = rng.choice("ACGT")
            s = "".join(s)
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def make_case(root):
    rng = random.Random(5)
    truth, coords = build(rng)
    ref_gb = root / "reference.gb"
    write_gb(ref_gb, truth, coords, "ref")
    reads = root / "reads.fastq"
    write_reads(truth, reads, rng)
    # One substitution in a codon in the middle of each gene: GA gets a stop, GB a
    # different sense codon. The first codon from the middle for which one exists.
    def substitute(gene, to_stop):
        g0, _ = coords[gene]
        for k in range(80, 180):
            pos = g0 + 3 * k
            codon = truth[pos:pos + 3]
            aa = str(Seq(codon).translate(table=CODE))
            for i in range(3):
                for base in "ACGT":
                    new = codon[:i] + base + codon[i + 1:]
                    is_stop = new in STOPS
                    if (new != codon and is_stop == to_stop
                            and (to_stop or str(Seq(new).translate(table=CODE)) != aa)):
                        return pos, new

    mid, stop = substitute("GA", True)
    mid_b, missense = substitute("GB", False)
    asm = list(truth)
    asm[mid:mid + 3] = stop
    asm[mid_b:mid_b + 3] = missense
    asm_seq = "".join(asm)
    asm_gb = root / "assembly.gb"
    write_gb(asm_gb, asm_seq, coords, "asm")
    return truth, asm_seq, coords, ref_gb, reads, asm_gb


def run(root, case, mode, no_reads_path):
    truth, asm_seq, coords, ref_gb, reads, asm_gb = case
    out = root / f"out_{mode}_{'noreads' if no_reads_path else 'reads'}"
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    record, = SeqIO.parse(str(asm_gb), "genbank")
    a, e = coords["GA"]
    problems = [{"gene": "GA", "start": a + 1, "end": e, "strand": "+",
                 "internal_stop_count": 1, "problem_reason": "INTERNAL_STOP"}]
    config = {"project": {"name": "t", "genetic_code": CODE},
              "input": {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
              "output": {"outdir": str(out)},
              "reads": {"hifi": str(reads), "technology": "hifi"},
              "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "threads": 4, "consensus_candidate": mode}}
    real = lc._extract_reads_from_bam
    if no_reads_path:
        lc._extract_reads_from_bam = lambda bam, ref, fa: 0
    try:
        entries = lc.repair_cds_local_consensus(config, record, problems, out, mode="apply")
    finally:
        lc._extract_reads_from_bam = real
    cds = {f.qualifiers["gene"][0]: str(f.extract(record.seq)).upper()
           for f in record.features if f.type == "CDS"}
    return out, entries, cds


failures = []


def check(ok, msg):
    print(("OK   " if ok else "FAIL ") + msg)
    if not ok:
        failures.append(msg)


def by_gene(entries, gene):
    return [e for e in entries if e["gene"] == gene]


def main():
    root = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/racon_candidate")
    root.mkdir(parents=True, exist_ok=True)
    case = make_case(root)
    truth, asm_seq, coords = case[:3]
    want = {g: truth[a:b] for g, (a, b) in coords.items()}
    asm_cds = {g: asm_seq[a:b] for g, (a, b) in coords.items()}

    # off
    out, entries, cds = run(root, case, "off", True)
    ga = by_gene(entries, "GA")
    check([e["action"] for e in ga] == ["SKIPPED_NO_READS_IN_BAM"], "off: GA stays SKIPPED, one entry")
    check(not (out / "05_local_consensus" / "racon").exists() and
          all("racon" not in e["tools"] for e in entries), "off: no racon directory, no racon in tools")
    check(cds == asm_cds, "off: the molecule is unchanged")

    # rescue
    out, entries, cds = run(root, case, "rescue", True)
    ga = by_gene(entries, "GA")
    check([e["action"] for e in ga] == ["SKIPPED_NO_READS_IN_BAM", "APPLIED"],
          "rescue: GA skipped by the reads, then APPLIED from racon")
    ev = ga[-1]["evidence"]
    check(ev.get("candidate_source") == "racon_consensus" and
          ev.get("primary_action") == "SKIPPED_NO_READS_IN_BAM" and
          ev.get("detected_by_consensus") is False and ev.get("racon_commands"),
          "rescue: the racon entry records its source, the primary action and the commands")
    check(ga[-1]["tools"].get("racon") not in (None, "unknown"), "rescue: racon version in tools")
    check(cds["GA"] == want["GA"], "rescue: GA equals the true gene")
    check(not by_gene(entries, "GB") and cds["GB"] == asm_cds["GB"],
          "rescue: GB, which nothing flagged, is left alone")

    # rescue_detect, no reads path
    out, entries, cds = run(root, case, "rescue_detect", True)
    gb = [e for e in by_gene(entries, "GB") if e["action"] == "APPLIED"]
    check(cds["GA"] == want["GA"] and cds["GB"] == want["GB"], "rescue_detect: GA and GB equal the true genes")
    check(len(gb) == 1 and gb[0]["problem"] == "CONSENSUS_DIFF" and
          gb[0]["evidence"]["detected_by_consensus"] is True and
          gb[0]["evidence"]["consensus_detect_margin_nt"] == 30 and
          gb[0]["evidence"]["primary_action"] is None,
          "rescue_detect: GB entered as CONSENSUS_DIFF, no primary attempt")
    check(not by_gene(entries, "GC") and cds["GC"] == want["GC"], "rescue_detect: GC has no entry")

    # rescue_detect, reads path on
    out, entries, cds = run(root, case, "rescue_detect", False)
    ga = by_gene(entries, "GA")
    check(len(ga) == 1 and ga[0]["action"] == "APPLIED" and
          "candidate_source" not in ga[0]["evidence"],
          "rescue_detect + reads: GA repaired by the reads, no racon attempt")
    check(cds["GA"] == want["GA"] and cds["GB"] == want["GB"], "rescue_detect + reads: both genes true")
    # the reads check of a racon candidate
    out, entries, cds = run(root, case, "rescue_detect", True)
    racon = [e for e in entries if e["action"] == "APPLIED"
             and e["evidence"].get("candidate_source") == "racon_consensus"]
    support = [x for e in racon for x in e["evidence"]["read_support"]]
    check(len(racon) == 2 and len(support) == 2 and
          all(2 * x["reads_for_candidate"] > x["reads"] > 20 for x in support),
          "read check: both racon candidates applied, one supported site each")
    check(all(asm_seq[x["start"]:x["end"]] != truth[x["start"]:x["end"]] for x in support),
          "read check: the sites are in the coordinates of the input molecule")
    check(all(any("--sam-hit-only" in c for c in e["commands"]) for e in racon) and
          not list((out / "05_local_consensus" / "racon").glob("reads_vs_molecule*")),
          "read check: the mapping is in the commands, the BAM is removed")

    # ties count against the candidate
    real_support = lc._read_support
    for n_for, want_action in ((1, "REJECTED_READS_DISAGREE"), (30, "REJECTED_READS_DISAGREE"),
                               (31, "APPLIED")):
        lc._read_support = lambda *a, n=n_for: [{"start": 0, "end": 61, "reads": 61,
                                                 "reads_for_candidate": n, "reads_for_input": 0}]
        try:
            out, entries, cds = run(root, case, "rescue_detect", True)
        finally:
            lc._read_support = real_support
        got = [e["action"] for e in by_gene(entries, "GB")]
        check(got == [want_action], f"read check: {n_for} of 61 for the candidate, rest ties: {got}")

    # a second, wrong change in GB: the reads are against it
    g0, g1 = coords["GB"]
    first = next(i for i in range(g0, g1) if asm_seq[i] != truth[i])
    for pos in range(first + 90, g1 - 60):
        codon_at = g0 + (pos - g0) // 3 * 3
        old = truth[codon_at:codon_at + 3]
        new = old[:pos - codon_at] + ("A" if truth[pos] != "A" else "C") + old[pos - codon_at + 1:]
        if new not in STOPS and Seq(new).translate(table=CODE) != Seq(old).translate(table=CODE):
            break
    bad = truth[pos - 30:pos] + new[pos - codon_at] + truth[pos + 1:pos + 31]
    real_racon = lc._racon_consensus

    def wrong_racon(*args):
        seq, cmds = real_racon(*args)
        assert truth[pos - 30:pos + 31] in seq
        return seq.replace(truth[pos - 30:pos + 31], bad), cmds

    lc._racon_consensus = wrong_racon
    try:
        out, entries, cds = run(root, case, "rescue_detect", True)
    finally:
        lc._racon_consensus = real_racon
    gb = by_gene(entries, "GB")
    check([e["action"] for e in gb] == ["REJECTED_READS_DISAGREE"] and cds["GB"] == asm_cds["GB"],
          f"read check: GB with a wrong second change is refused and left alone: "
          f"{[e['action'] for e in gb]}")
    sites = gb[0]["evidence"].get("read_support", [])
    check(len(sites) == 2 and
          [2 * x["reads_for_candidate"] > x["reads"] for x in sites] == [True, False] and
          sites[1]["start"] <= pos < sites[1]["end"],
          "read check: the reads accept the first site and refuse the wrong one")
    check(gb[0]["candidate"]["sequence_nt"] is not None, "read check: the refused candidate is kept")
    check(cds["GA"] == want["GA"], "read check: GA, supported, is still applied")

    # _difference_sites and _infix_distance
    rng = random.Random(11)
    a = "".join(rng.choice("ACGT") for _ in range(400))
    flip = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]
    check(lc._difference_sites(a, a) == [], "_difference_sites: none between equal stretches")
    check(lc._difference_sites(a, flip(flip(a, 100), 110)) == [(70, 141, 70, 141)],
          "_difference_sites: two changes 10 nt apart are one site, ±30")
    check(len(lc._difference_sites(a, flip(flip(a, 100), 200))) == 2,
          "_difference_sites: two changes 100 nt apart are two sites")
    (a0, a1, b0, b1), = lc._difference_sites(a, a[:200] + "GGG" + a[200:])
    check((a1 - a0, b1 - b0) == (60, 63), "_difference_sites: an insertion lengthens only the new window")

    def dp(q, t):
        prev = [0] * (len(t) + 1)
        for i, c in enumerate(q, 1):
            cur = [i]
            for j, d in enumerate(t, 1):
                cur.append(min(prev[j - 1] + (c != d), prev[j] + 1, cur[-1] + 1))
            prev = cur
        return min(prev)

    pairs = [("".join(rng.choice("ACGT") for _ in range(rng.randint(1, 90))),
              "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 130)))) for _ in range(400)]
    check(all(lc._infix_distance(q, t) == dp(q, t) for q, t in pairs),
          "_infix_distance equals dynamic programming on 400 pairs")

    rows = (out / "05_local_consensus" / "summary.tsv").read_text().splitlines()[1:]
    check(len({r.split("\t")[0] for r in rows}) == len(rows), "summary.tsv has one row per gene")

    # errors
    try:
        run(root, case, "maybe", True)
        check(False, "unknown consensus_candidate raises")
    except ValueError as e:
        check("consensus_candidate" in str(e), "unknown consensus_candidate raises ValueError")
    real = shutil.which
    lc.shutil.which = lambda name: None
    try:
        run(root, case, "rescue", True)
        check(False, "missing racon raises")
    except RuntimeError as e:
        check("racon" in str(e), "missing racon raises RuntimeError")
    finally:
        lc.shutil.which = real

    # segment across the origin
    rng = random.Random(3)
    mol = "".join(rng.choice("ACGT") for _ in range(300))
    region = mol[270:] + mol[:60]
    check(lc._racon_segment(region, mol) == region, "_racon_segment follows the molecule across the origin")
    check(lc._racon_segment("A" * 40, mol) == "", "_racon_segment is empty when nothing matches")

    print("\nTEST OK" if not failures else f"\nTEST FAILED: {len(failures)}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
