from __future__ import annotations
from pathlib import Path
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import (AfterPosition, BeforePosition, CompoundLocation,
                            FeatureLocation)
from .io import read_record, write_record, feature_name, normalize_gene_name
from .local_consensus import _load_ref_proteins
from .utils import (ANCHOR_MIN_COV, ANCHOR_TBLASTN_EVALUE, _run_tblastn, ensure_dir,
                    safe_get)

def find_gene_feature(record, gene_name: str):
    target = normalize_gene_name(gene_name).upper()
    # The CDS or RNA before its gene feature: a repair widens the CDS, and the gene
    # feature follows it only in the final step.
    for feat in sorted(record.features, key=lambda f: f.type not in ("CDS", "tRNA", "rRNA")):
        if feat.type == "source":
            continue
        names = []
        for key in ("gene", "product", "note"):
            names.extend(feat.qualifiers.get(key, []))
        normed = [normalize_gene_name(x).upper() for x in names]
        if target in normed:
            return feat
    return None

def rotate_seq(seq, cut_1based: int):
    # cut_1based is first base of new sequence
    i = cut_1based - 1
    return seq[i:] + seq[:i]

def remap_pos(pos0: int, cut0: int, n: int) -> int:
    # input/output 0-based
    return (pos0 - cut0) % n

def remap_feature_simple(feat, cut0: int, n: int):
    # Remap part by part: in a join() that crosses the old origin, the location's
    # start/end are 0 and n, and remapping that pair returns the whole molecule.
    # Parts stay in biological order (5'→3' of the transcript), which on the −
    # strand runs from the highest coordinate to the lowest.
    parts = []
    def at(old, pos):
        # < and > say the feature is partial there: the new position keeps the mark.
        return type(old)(pos) if isinstance(old, (BeforePosition, AfterPosition)) else pos

    for p in feat.location.parts:
        s = remap_pos(int(p.start), cut0, n)
        e = s + (int(p.end) - int(p.start))
        if e <= n:
            pieces = [FeatureLocation(at(p.start, s), at(p.end, e), strand=p.strand)]
        else:
            # A parte cruza a nova origem.
            pieces = [FeatureLocation(at(p.start, s), n, strand=p.strand),
                      FeatureLocation(0, at(p.end, e - n), strand=p.strand)]
            if p.strand == -1:
                pieces.reverse()
        for q in pieces:
            prev = parts[-1] if parts else None
            # Parts that are contiguous after rotation become one again.
            if prev is not None and q.strand != -1 and int(prev.end) == int(q.start):
                parts[-1] = FeatureLocation(prev.start, q.end, strand=q.strand)
            elif prev is not None and q.strand == -1 and int(q.end) == int(prev.start):
                parts[-1] = FeatureLocation(q.start, prev.end, strand=q.strand)
            else:
                parts.append(q)
    new_feat = feat
    operator = getattr(feat.location, "operator", "join")
    new_feat.location = (parts[0] if len(parts) == 1
                         else CompoundLocation(parts, operator=operator))
    return new_feat

def _remapped_record(rec, cut0: int, suffix: str, note: str):
    """The circular record rec with its origin moved to the 0-based position cut0."""
    n = len(rec.seq)
    new = rec[:]
    new.seq = rotate_seq(rec.seq, cut0 + 1)
    new.id = rec.id + suffix
    new.name = new.id[:16]
    new.description = rec.description + note

    remapped = []
    for f in rec.features:
        if f.type == "source":
            nf = f
            nf.location = FeatureLocation(0, n, strand=1)
        else:
            nf = remap_feature_simple(f, cut0, n)
        remapped.append(nf)
    new.features = remapped
    return new

def split_genes(hits: dict, lengths: dict, n: int, pad: int) -> dict:
    """Genes the origin splits, from tblastn hits of the reference proteins.

    hits: gene -> [(qstart, qend, sstart, send, bitscore)]; lengths: gene -> residues;
    n: molecule length. A gene is split when its best hit, extended over the residues
    it leaves unaligned, runs past an end of the linear sequence. Beyond pad nt,
    another hit on the same strand must have those residues at the other end; up to
    pad nt they are too few for a hit of their own, and the overflow is enough.

    Returns gene -> (start, end), 0-based on the molecule, one of them outside [0, n].
    """
    split = {}
    for gene, found in hits.items():
        size = lengths[gene]
        qs, qe, ss, se, _ = max(found, key=lambda h: h[4])
        if (qe - qs + 1) / size < ANCHOR_MIN_COV:
            continue
        plus = ss <= se
        before, after = (qs - 1) * 3, (size - qe) * 3
        start = min(ss, se) - 1 - (before if plus else after)
        end = max(ss, se) + (after if plus else before)
        for over, left in ((-start, True), (end - n, False)):
            if over <= 0:
                continue
            if over <= pad:
                split[gene] = (start, end)
                continue
            for q0, q1, s0, s1, _ in found:
                there = (min(s0, s1) - 1 >= n - over - pad if left
                         else max(s0, s1) <= over + pad)
                # The residues past a left end come before the best hit's on the
                # plus strand and after them on the minus strand.
                missing = (q0 + q1) / 2 < qs if left == plus else (q0 + q1) / 2 > qe
                if (s0 <= s1) == plus and there and missing:
                    split[gene] = (start, end)
    return split

def clear_origin(taken: list, n: int) -> int | None:
    """Middle of the longest stretch of a circle of n nt that no interval covers.

    taken: (start, end), 0-based half-open; an interval may run past either end.
    None when the whole circle is covered.
    """
    covered = bytearray(n)
    for s, e in taken:
        for i in range(s, e):
            covered[i % n] = 1
    if 1 not in covered:
        return 0
    first = covered.index(1)
    best, cut, run = 0, None, 0
    for i in range(first + 1, first + n + 1):
        if covered[i % n]:
            if run > best:
                best, cut = run, (i - run + run // 2) % n
            run = 0
        else:
            run += 1
    return cut

def move_origin_off_split_genes(config: dict, input_gb: Path, outdir: Path) -> Path:
    """Move the origin of a circular molecule out of any gene it splits.

    Rotating to project.rotate_to relies on the annotation, and an error that cuts the
    annotation of that gene short, or in two, leaves the origin inside the gene. Local
    consensus then replaced the annotated part only and the rest of the gene stayed at
    the other end of the molecule, written twice (COX1, in 9 of 779 benchmark runs).
    The reference proteins show such a gene, and the origin goes to the middle of the
    longest stretch clear of it and of every annotated CDS and RNA. No base changes,
    and the rotation after the repairs sets the origin on project.rotate_to again.

    Returns input_gb when no gene is split or no clear stretch exists.
    """
    ref_gb = safe_get(config, ["input", "reference_gb"], None)
    if not ref_gb:
        return input_gb
    code = int(safe_get(config, ["project", "genetic_code"], 5))
    pad = int(safe_get(config, ["local_consensus", "shift_nt"], 60))
    threads = int(safe_get(config, ["local_consensus", "threads"], 8))
    proteins = {g: p.rstrip("*") for g, p in _load_ref_proteins(Path(ref_gb), code).items()}
    if not proteins:
        return input_gb
    rec, _ = read_record(input_gb)
    n = len(rec.seq)

    genome_fa = outdir / "origin_check_genome.fa"
    genome_fa.write_text(f">molecule\n{str(rec.seq).upper()}\n")
    prot_fa = outdir / "origin_check_ref.fa"
    prot_fa.write_text("".join(f">{g}\n{p}\n" for g, p in proteins.items()))
    tsv = outdir / "origin_check_tblastn.tsv"
    _run_tblastn(prot_fa, genome_fa, code, tsv, threads, ANCHOR_TBLASTN_EVALUE)
    hits: dict = {}
    for line in tsv.read_text().splitlines():
        p = line.split("\t")
        hits.setdefault(p[0], []).append(
            (int(p[6]), int(p[7]), int(p[8]), int(p[9]), float(p[11])))

    split = split_genes(hits, {g: len(p) for g, p in proteins.items()}, n, pad)
    if not split:
        return input_gb
    names = ",".join(sorted(split))
    taken = [(int(p.start), int(p.end)) for f in rec.features
             if f.type in ("CDS", "tRNA", "rRNA") for p in f.location.parts]
    cut0 = clear_origin(taken + [(s - pad, e + pad) for s, e in split.values()], n)
    if cut0 is None:
        print(f"      Origin splits {names}; no stretch free of genes to move it to")
        return input_gb

    new = _remapped_record(rec, cut0, "_origin_moved", f" [origin moved off {names}]")
    out_gb = outdir / f"{input_gb.stem}.origin_moved.gb"
    write_record(new, out_gb, "genbank")
    extents = ";".join(f"{g}:{s}-{e}" for g, (s, e) in sorted(split.items()))
    with open(outdir / "origin_moved.tsv", "w", encoding="utf-8") as r:
        r.write("split_genes\textents_0based\tcut_position_1based\toutput\n")
        r.write(f"{names}\t{extents}\t{cut0 + 1}\t{out_gb}\n")
    print(f"      Origin splits {names}; moved to position {cut0 + 1}")
    return out_gb

def rotate_to_gene(config: dict, outdir: Path):
    topology = str(safe_get(config, ["project", "topology"], "circular"))
    if topology != "circular":
        # Rotating a linear molecule joins its two ends into a false junction.
        raise RuntimeError(f"Rotation needs a circular molecule (project.topology = {topology}).")
    ensure_dir(outdir)
    mitogenome = config["input"]["mitogenome"]
    gene = config["project"]["rotate_to"]
    # as_is (default) cuts at the gene's lowest coordinate, whatever its strand.
    # forward reverse-complements the molecule before cutting when the target gene
    # is on the − strand, so that it starts at the gene's first codon and not its
    # last: without this, choosing a − strand gene (ND6 in most vertebrates, or a
    # tRNA) silently yields a molecule that starts at the end of the chosen gene.
    strand_mode = (safe_get(config, ["project", "rotate_to_strand"], "as_is")
                   or "as_is").strip().lower()
    if strand_mode not in ("as_is", "forward"):
        raise RuntimeError(
            f"project.rotate_to_strand must be `as_is` or `forward`, got `{strand_mode}`."
        )
    rec, fmt = read_record(mitogenome)
    feat = find_gene_feature(rec, gene)
    if feat is None:
        raise RuntimeError(f"Gene `{gene}` was not found in current annotation. In v0.1, rotation requires an annotated GenBank input.")
    reversed_molecule = False
    if strand_mode == "forward" and feat.location.strand == -1:
        rec = rec.reverse_complement(
            id=rec.id, name=rec.name, description=rec.description,
            features=True, annotations=True, dbxrefs=True,
        )
        feat = find_gene_feature(rec, gene)
        if feat is None:
            raise RuntimeError(
                f"Gene `{gene}` disappeared after reverse-complementing the molecule."
            )
        reversed_molecule = True
    cut_1based = int(feat.location.start) + 1
    cut0 = cut_1based - 1

    new = _remapped_record(
        rec, cut0, f"_rotated_to_{gene}",
        f" [rotated to {gene}]" + (" [reverse complemented]" if reversed_molecule else ""))

    out_gb = outdir / f"{Path(mitogenome).stem}.rotated_to_{gene}.gb"
    write_record(new, out_gb, "genbank")

    with open(outdir / "rotation_report.tsv", "w", encoding="utf-8") as r:
        r.write("rotate_to\told_start\told_end\tstrand\tcut_position_1based\t"
                "strand_mode\tmolecule_reverse_complemented\toutput\n")
        strand = "+" if feat.location.strand == 1 else "-" if feat.location.strand == -1 else "."
        r.write(f"{gene}\t{int(feat.location.start)+1}\t{int(feat.location.end)}\t{strand}\t"
                f"{cut_1based}\t{strand_mode}\t{reversed_molecule}\t{out_gb}\n")
    return out_gb
