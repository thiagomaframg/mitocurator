#!/usr/bin/env python3
"""Standalone test: subprocesses, configured tools and configured inputs.

Paths with spaces broke the shell command strings; a mapper that failed was hidden
by samtools succeeding; a configured read file that did not exist was dropped in
silence; an empty summary.tsv was not written, so the report showed an earlier run.

Needs minimap2, samtools, bcftools, tblastn, blastn and MAFFT on the PATH.
"""
import json
import random
import sys
import tempfile
from pathlib import Path

import pysam
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator import report
from mitocurator.local_consensus import (_mafft_consensus,
                                         _map_and_filter, _resolve_reads, _run_blastn)
from mitocurator.polish import run_global_polish
from mitocurator.utils import (_run_tblastn, load_config, run_pipeline, tool,
                               which_or_path)

rng = random.Random(9)
fails = []


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  {detail}"))
    if not ok:
        fails.append(name)


def raises(fn, kind):
    try:
        fn()
    except kind:
        return True
    return False


with tempfile.TemporaryDirectory(prefix="mito curator $(x) ") as d:
    d = Path(d)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
              if a + b + c not in ("TAA", "TAG")]     # code 5
    gene = "ATG" + "".join(rng.choice(codons) for _ in range(200))
    genome = d / "genome one.fa"
    genome.write_text(f">m\n{gene}\n")
    prot = d / "prot one.fa"
    prot.write_text(f">p\n{Seq(gene).translate(table=5)}\n")
    reads = d / "my reads.fastq"
    reads.write_text("".join(f"@r{i}\n{gene}\n+\n{'I' * len(gene)}\n" for i in range(6)))

    _run_tblastn(prot, genome, 5, d / "t blastn.tsv", 1, 1e-3)
    check("tblastn", (d / "t blastn.tsv").stat().st_size > 0)
    _run_blastn(genome, genome, d / "blast n.tsv", 1e-5)
    check("blastn", (d / "blast n.tsv").stat().st_size > 0)
    cons = _mafft_consensus([gene] * 5, genome, d, 2, 0.5, 0.7, 5, 500)[0]
    check("MAFFT", cons == gene, len(cons))
    bam = d / "mapped one.bam"
    _map_and_filter([str(reads)], "-ax map-hifi", genome, bam, 2, 0)
    with pysam.AlignmentFile(str(bam)) as fh:
        check("minimap2 | samtools", sum(1 for _ in fh) == 6)

    wrong = d / "asm one.fa"
    wrong.write_text(f">m\n{gene[:300]}{'A' if gene[300] != 'A' else 'C'}{gene[301:]}\n")
    deep = d / "deep reads.fastq"
    deep.write_text("".join(f"@d{i}\n{gene}\n+\n{'I' * len(gene)}\n" for i in range(30)))
    polish_cfg = {"polish": {"enabled": True, "hifi": {"reads": str(deep), "threads": 2}}}
    for n in (1, 2):
        polished = run_global_polish(polish_cfg, wrong, d / "polish out")
        got = "".join(polished.read_text().split("\n")[1:])
        check(f"polish, run {n} in the same folder", got == gene, len(got))

    out = d / "out.txt"
    check("a failing step of a pipeline is an error",
          raises(lambda: run_pipeline(["sh", "-c", "echo x; exit 17"], ["cat"], stdout=out),
                 RuntimeError))
    check("and leaves no output file", not out.exists())

    check("a directory is not an executable", which_or_path(str(d)) is None)
    check("a file without execute permission is not one", which_or_path(str(genome)) is None)

    cfg = d / "c.yaml"
    cfg.write_text("tools:\n  tblastn: /opt/other/tblastn\n")
    load_config(cfg)
    check("the configured executable is the one called", tool("tblastn") == "/opt/other/tblastn")
    cfg.write_text("{}\n")
    load_config(cfg)
    check("and the name on the PATH by default", tool("tblastn") == "tblastn")

    r1 = {"technology": "illumina", "illumina_r1": str(reads), "illumina_r2": str(d / "no")}
    check("a missing mate is an error", raises(lambda: _resolve_reads(r1), FileNotFoundError))
    check("reads of two technologies are an error", raises(
        lambda: _resolve_reads({"technology": "hifi", "hifi": str(reads),
                                "ont": str(reads)}), ValueError))
    check("no reads configured is not", _resolve_reads({}) == [])

    lc = d / "lc"
    lc.mkdir()
    log = [{"gene": "ND5", "action": "SUGGEST", "run_id": "a", "problem": "X"},
           {"gene": "ND1", "action": "REJECTED_LOW_IDENTITY", "run_id": "b", "problem": "X"},
           {"gene": "ND1", "action": "SUGGEST", "run_id": "b", "problem": "TERMINAL_STOP_READS"}]
    (lc / "audit_log.jsonl").write_text("".join(json.dumps(x) + "\n" for x in log))
    (lc / "summary.tsv").write_text("gene\tproblem\taction\trun_id\nND1\tX\tSUGGEST\tb\n")
    got = [a["action"] for a in report._last_run_entries(lc)]
    check("both entries of the gene in the last run, none of the earlier one",
          got == ["REJECTED_LOW_IDENTITY", "SUGGEST"], got)
    (lc / "summary.tsv").write_text("gene\tproblem\taction\trun_id\n")
    check("a run with no rows shows none", report._last_run_entries(lc) == [])

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
