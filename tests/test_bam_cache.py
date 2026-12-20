#!/usr/bin/env python3
"""Standalone test: the per-gene BAM is reused only while its inputs are unchanged.

The cache was keyed on coordinates and strand alone, so a run reusing an output
directory with another FASTQ (or preset, min_mq, region sequence) kept the old reads.

Needs minimap2 and samtools on the PATH.
"""
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator.local_consensus import _extract_reads_from_bam, _map_region

rng = random.Random(3)
fails = []


def seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def check(name, ok):
    print(f"{'OK  ' if ok else 'FAIL'} {name}")
    if not ok:
        fails.append(name)


def write_reads(path, source, n=10):
    path.write_text("".join(f"@r{i}\n{source[i:i + 2000]}\n+\n{'I' * 2000}\n" for i in range(n)))


with tempfile.TemporaryDirectory() as d:
    d = Path(d)
    region = d / "region.fa"
    target, other = seq(3000), seq(3000)
    region.write_text(f">region_X\n{target}\n")
    reads, bam = d / "reads.fastq", d / "mapped.filtered.bam"
    versions = {"minimap2": "x", "samtools": "y"}

    def run(preset="-ax map-hifi", min_mq=20):
        cmds = _map_region([str(reads)], preset, region, bam, 2, min_mq, versions)
        return bool(cmds), _extract_reads_from_bam(bam, "region_X", d / "out.fa")

    write_reads(reads, target)
    check("first run maps", run() == (True, 10))
    check("same inputs reuse the BAM", run() == (False, 10))

    write_reads(reads, other, n=9)          # another FASTQ under the same name
    check("changed FASTQ remaps", run() == (True, 0))

    write_reads(reads, target)
    run()
    check("changed min_mq remaps", run(min_mq=30)[0])
    check("changed preset remaps", run(preset="-ax map-ont", min_mq=30)[0])

    region.write_text(f">region_X\n{target[:2900]}\n")
    check("changed region sequence remaps", run(preset="-ax map-ont", min_mq=30)[0])

    versions["minimap2"] = "z"
    check("changed mapper version remaps", run(preset="-ax map-ont", min_mq=30)[0])

    Path(str(bam) + ".bai").unlink()
    check("missing index remaps", run(preset="-ax map-ont", min_mq=30)[0])

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
