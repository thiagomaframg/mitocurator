# Outputs

Everything a run writes goes under `output.outdir`. This page says what each file
is and which column answers which question. For the one file you will spend your
time in, see [reviewing the audit log](reviewing-the-audit-log.md).

```
report_<organism>.html  the review page — start here
00_logs/              tool_check.tsv
01_polish/            global polish (only when polish.enabled)
02_rotation/          refined.rotated_to_<GENE>.gb, rotation_report.tsv,
                      before_refinement/ (circular molecules)
03_mitfi_fallback/    audit.json
04_refinement/        refined.gb, expected_gene_set.tsv, added_features.tsv,
                      rrna_trimmed.tsv, missing_gene_candidates.tsv,
                      cds_refinement_candidates.tsv, missing_tblastn/, coord_shift/
05_local_consensus/   audit_log.jsonl, summary.tsv, genome.fa, <GENE>/…,
                      repaired.gb (apply mode only)
06_gene_qc/           gene_qc.tsv, problematic_features.tsv, cds_coordinate_qc.tsv,
                      intergenic_regions.tsv, diagnostic_summary.md
07_final_molecule/    final_molecule.gb, final_molecule.fasta,
                      final_molecule_report.md, final_molecule_feature_inventory.tsv,
                      at_rich_region.tsv
```

The numeric prefixes follow the order in which the folders are first written; the
full order is `00_logs → 01_polish → 02_rotation/before_refinement →
03_mitfi_fallback → 04_refinement → 05_local_consensus → 02_rotation →
06_gene_qc → 07_final_molecule`. A step that is off or does not apply writes no
folder. The names of three of them are configurable under `output.step_dirs`.

## Three things to know before reading any of it

**`audit_log.jsonl` is append-only, across runs.** Running the pipeline twice on
the same `outdir` does not replace the log — it adds to it. A real log from an
anuran sample holds 25 entries — 10 genes plus one molecule-level entry —
because the step ran six times while parameters were being settled. Read it by `timestamp`: the **last** entry
for a gene is the current one, and everything above it is history.

**`summary.tsv` is the opposite** — overwritten on each run, and only when that
run produced at least one row. So the log and the summary can disagree: the
summary shows the last run, the log shows all of them. If a run proposed nothing,
the `summary.tsv` sitting there is the previous run's.

**In `suggest` mode nothing downstream sees the repairs.** No `repaired.gb` is
written, so rotation, `06_gene_qc` and `07_final_molecule` all run on the
*uncorrected* `refined.gb`. That is intentional — while you are reviewing
candidates, the reports should describe the molecule as it is, not as it would
be. It does mean the final GenBank of a `suggest` run is not a curated molecule.

## report_&lt;organism&gt;.html

One self-contained page, no network needed, opened straight from the run
directory. Named after `project.organism` (`report_Genus_species.html`), or
`report.html` when the config sets none. Written at the end of `run` (`report.enabled`, default on), or for an
existing directory with `mitocurator report --config <config>`.

- **Map** of `final_molecule.gb`, the file opened in Artemis, CDS with a candidate
  outlined. In a `suggest` run nothing is applied, so it is the input molecule
  rotated to `project.rotate_to`. A feature that crosses the origin is drawn part
  by part. The candidate evidence below stays in `refined.gb` coordinates, the
  ones the splice uses.
- **Candidates** from this run's `05_local_consensus` — the last audit-log entry of
  each gene in `summary.tsv`, so earlier runs in the append-only log do not
  reappear. Next to what the gates measured, three checks they do not make:
  where the candidate actually lands in the assembly against the span the splice
  would excise (a misplaced splice deletes or duplicates bases outside the gene
  without changing its length); which bases of neighbouring features the splice
  would change, and how many to `N`; and a candidate identical to the annotated
  CDS, whose application changes nothing. None of these changes a verdict.
- **Positions with two bases**: where the reads split between two bases, over the
  whole molecule, with the counts, the strands, the residue each base gives and what the
  candidate does there; a site where the candidate chooses one is highlighted. Suspect
  sites are in a closed list below, with the reason. In a `suggest` run, a checkbox
  approves writing the majority base over an ambiguity code of the input. See
  [the audit log](reviewing-the-audit-log.md#two_base_sites-positions-where-the-reads-have-two-bases).
- **Apply config.** In a `suggest` run each SUGGEST candidate has a checkbox, and
  the page writes this run's config with `local_consensus.mode: apply`,
  `apply_genes`, `approved_candidates` and `approved_two_base_sites` set to what was
  ticked, and
  `output.outdir` ending in `_apply_output`. **Copy apply config** puts it on the
  clipboard, to be pasted into a new file; with nothing ticked the button is off.
- **Evidence per gene**: the read counts at each filter, and the global protein
  alignment (BLOSUM62) of the annotated CDS and of the candidate against the
  reference protein, differences highlighted.
- **Reference proteins**: the accession and organism each gene's protein came
  from. `input.reference_gb` may hold several records, and the last one carrying
  a gene is the one used, without a message anywhere else; this table names the
  records it overrode and marks a partial CDS (`<`/`>`), against which a gene can
  come out short.
- **CDS QC** from `06_gene_qc/gene_qc.tsv`.

## 00_logs/tool_check.tsv

One row per external tool, written before anything else runs.

| Column | |
|---|---|
| `tool` | `minimap2`, `samtools`, `bcftools`, `blastn`, `tblastn`, `blastp`, `mafft`, `seqkit`, `arwen`, `racon`, plus MitoFinder when `tools.mitofinder.enabled` |
| `status` | `OK`, `MISSING`, `MISSING (optional)`, `CHECK`, `UNKNOWN` |
| `configured` | what the config asked for (a bare name means "find it on `PATH`") |
| `resolved_or_detail` | the path it resolved to |

A `MISSING` here is not fatal by itself — the step that needs that tool is the
one that fails. `MISSING (optional)` marks a tool this config does not call:
`arwen`, `blastp` and `seqkit`, `bcftools` without polishing and `racon` without
`consensus_candidate`.

## 02_rotation

`refined.rotated_to_<GENE>.gb` plus a one-line `rotation_report.tsv` giving the
gene, its coordinates before the cut, and `cut_position_1based`. Rotation is
wrapped in a `try`: if `project.rotate_to` names a gene that is not in the
annotation, the step prints why it was skipped and the run continues unrotated.

A circular molecule is rotated twice. `before_refinement/` holds the first pass,
made on the input annotation before MiTFi, refinement and local consensus, so that
no gene reaches them split by the annotator's arbitrary origin: a gene crossing
the origin arrives truncated, and its repair duplicated the part already present
at the other end of the molecule. The second pass, after the repairs, is the one
in `02_rotation/` itself.

The first pass follows the annotation, so an error that cuts the annotation of
`rotate_to` short, or in two, leaves the origin inside that gene. The reference
proteins are searched for such a gene (`origin_check_tblastn.tsv`): its best hit,
extended over the residues it leaves unaligned, runs past one end of the sequence.
Beyond `local_consensus.shift_nt`, another hit on the same strand must have those
residues at the other end; up to it, they are too few for a hit of their own, and
the overflow is enough. A whole gene at the very end of the sequence also
overflows when the reference protein is a few residues longer; moving the origin
does it no harm. The origin then goes to the middle of the longest stretch clear
of that gene and of every annotated CDS and RNA, in `*.origin_moved.gb`, and
`origin_moved.tsv` records the split genes, their extents and the cut (position in
the file the first pass wrote, or in the input when that pass was skipped). No
base changes. Everything from MiTFi to local consensus, audit-log coordinates
included, refers to this molecule; the second pass rotates to `rotate_to` as
usual. The reference is needed: without `input.reference_gb`, or when every
stretch is covered, the origin stays where it was. A fragment longer than
`shift_nt` that tblastn does not hit is not seen.

## 03_mitfi_fallback/audit.json

Whether the tRNA set was re-annotated, and why. The fallback fires on a
`tRNA-Stop` call or on a tRNA count below `mitfi.expected_trna_count`.

```json
{
  "mitfi_triggered": false,
  "trigger_reason": null,
  "trnas_before": 22, "trnas_after": 22,
  "arwen_kept": 22, "arwen_removed": [],
  "mitfi_added": [],
  "gap_rescan": { "n_gaps": 0, "min_gap_nt": 60 }
}
```

`gap_rescan` is the second pass: a tRNA that loses to every other hit over the
whole molecule can still be called inside an isolated intergenic window. In the
stingless bee contig that pass is what recovered the 22nd tRNA.

## 04_refinement

`refined.gb` is the annotation with the refinement step's own additions, and it
is the input to everything downstream.

- **`expected_gene_set.tsv`** — one row per expected gene: `PRESENT`, `MISSING`
  or `DUPLICATED`, with the copy count; a protein-coding gene that
  `input.reference_gb` does not annotate (ATP8 in nematodes) is
  `NOT_IN_REFERENCE` and is not searched for. The first place to look at a new
  sample.
- **`added_features.tsv`** — features this step added, with evidence. The control
  region lands here, with `at_content`, `repeat_max_copies` and `confidence`.
  `confidence: high` means a flanking tRNA anchor located it rather than the A+T
  scan — which is not the same as right, see below. Which flank pair matched goes
  into the feature's `inference` qualifier in the GenBank, not into this TSV.
- **`rrna_trimmed.tsv`** — each rRNA end pulled back to the boundary of the tRNA it
  ran into: old and new coordinates, nt removed, the tRNA and the `action`
  (`TRIMMED`, or `REVIEW_OPPOSITE_STRAND` for an overlap with a tRNA of the other
  strand, which is listed and left as it is). Header only when there is no such end.
- **`missing_gene_candidates.tsv`** — for each gene with no CDS in the
  annotation, the ORFs that could be it: coordinates, length, frame, internal
  stop count, the flanking features, and a `decision_hint`
  (`TBLASTN_LOCATED`, `STRONG_CANDIDATE_REGION`, `LOW_PRIORITY`). Sorted so that the
  top row per gene is the best candidate, which is the one that reaches the
  repair step.
- **`cds_refinement_candidates.tsv`** — annotated CDS that need work, with the
  reason in `problem_reason`: `INTERNAL_STOP`, `INCOMPLETE_LENGTH`,
  `INCOMPLETE_COVERAGE`, `AMBIGUOUS_BASES` or `COORD_SHIFT`. `delta_start` and `delta_end` are the
  tblastn hit minus the annotation, in nt.

Both candidate TSVs are what the repair step consumes. If one is empty, that
class of problem produced nothing to repair.

## 05_local_consensus

The repair step. `genome.fa` is the molecule it worked from; each gene gets a
subdirectory holding its reference protein, the extracted region, the BAM, the
MAFFT alignment, and — for candidates it kept — `<GENE>_candidate.fa` and
`<GENE>_candidate_protein.fa`.

**`summary.tsv`** is one row per gene of the last run:

```
gene  problem      action   stops_before  stops_after  n_fraction  length_nt
ND5   COORD_SHIFT  SUGGEST  0             0            0.0006      1743
ND1   COORD_SHIFT  SUGGEST  0             0            0.0021      960
```

It is a triage list, not a decision: `action` tells you whether a candidate
survived the gates, and the three numbers tell you whether it is worth opening
the log entry. `problem` is the trigger that sent the gene there — see the audit
log page, including what the field meant in logs written before 2026-11-11.

**`audit_log.jsonl`** is where the decision actually lives: one JSON object per
gene per run, with the evidence, the candidate, the gates it passed, every
command line and every tool version. [Reading it is its own
page](reviewing-the-audit-log.md).

**`repaired.gb`** exists only in `apply` mode, and is what rotation and the final
steps then run on.

## 06_gene_qc

**`gene_qc.tsv`** — every feature of the molecule, one row each. For CDS it
carries `length_nt`, `length_aa`, `multiple_of_three`, `internal_stop_count`,
`internal_stop_positions`, `terminal_stop`, and a verdict:

| `status` / `decision_hint` | |
|---|---|
| `OK` | nothing to flag |
| `PROBLEM` / `CHECK_INTERNAL_STOP` | translates with internal stops |
| `PROBLEM` / `CHECK_LENGTH_NOT_MULTIPLE_OF_THREE` | length not a multiple of 3 |
| `PROBLEM` / `CHECK_FRAMESHIFT_AND_INTERNAL_STOP` | both — the frameshift signature |
| `PROBLEM` / `CHECK_TERMINAL_STOP` | no stop codon at the 3' end, and no T/TA flush against the next gene |
| `PROBLEM` / `CHECK_START_CODON` | the first codon is not a start codon of `project.genetic_code` |
| `PROBLEM` / `CHECK_STOP_OVERRUN` | the CDS runs 4–30 nt into a same-strand tRNA or rRNA to a full stop, although a T or TA stop in frame sits just before it |
| `TRNA_LENGTH_ARTIFACT` | a tRNA outside 50–200 nt, usually a circular wrap artifact |

The `comment` column names every stop and start finding of a CDS, including on a
row that already carries another hint; when several apply, the hint is the first
of `CHECK_TERMINAL_STOP`, `CHECK_START_CODON` and `CHECK_STOP_OVERRUN`. An end the
annotation declares partial (`<` or `>`) is not judged. These three checks only
report: no coordinate or base is changed. A flag
asks for a look, not necessarily a fix — some genes are known to begin on a codon
outside the table (*COX1* starting at CCG in *Drosophila*).

For `CHECK_STOP_OVERRUN` the comment gives the position the CDS would end at. On
188 flagged CDS from MitoFinder annotations of 147 species, that position was the
RefSeq 3' end in 171 (91 %) and the full stop was in 4; most of the other 13 were
mammalian *ND3* before tRNA-Arg, where RefSeq ends one base earlier. Agreement with
RefSeq is not experimental proof of the boundary. Overlaps of 1–2 nt are not
flagged: there RefSeq keeps the full stop about as often as not.

**`problematic_features.tsv`** is the same table filtered to the flagged rows. A
header-only file means no CDS was flagged by these rules — which is not the same
as "the annotation is right", because these rules see only the translation.

**`cds_coordinate_qc.tsv`** is the check that *does* see a displaced gene. Each
reference protein is placed back on the molecule with `tblastn` and the annotated
boundaries are compared with the hit:

| `status` | |
|---|---|
| `COORD_EXACT` | annotation and hit agree |
| `COORD_SHIFT` | they disagree — `delta_start_nt` / `delta_end_nt` / `delta_length_nt` say by how much, genomic, hit minus annotation |
| `COORD_DIFFERENT_LOCUS` | the hit is somewhere else entirely |
| `COORD_NO_TBLASTN_HIT` | the reference protein does not hit this molecule |
| `COORD_NO_REFERENCE` | no reference protein for this gene |
| `CDS_ABSENT_FROM_ANNOTATION` | the reference has the gene and the molecule has no CDS for it |

Three columns are what make a `COORD_SHIFT` actionable rather than noise:

- `neighbor_support` — `start:tblastn`, `end:tblastn`, `start:annotation`… It
  names the boundary that the *flanking feature* corroborates. tRNAs and rRNAs
  come from a different annotator (MiTFi, not the CDS annotator), so they are
  independent evidence: a gap of 0 nt to the neighbour on the side the hit
  proposes is a real argument for the hit.
- `crosses_rna` — the annotated CDS runs through a tRNA or rRNA.
- `rna_clamp_start_nt` / `rna_clamp_end_nt` — how much the extrapolated part of
  the hit had to be pulled back out of a neighbouring RNA.

A small `delta` is often not an error at all. Measured across 11 anuran
mitogenomes against references from other families, of 92 boundary
disagreements 52 were exactly 3 nt and 15 were 6 nt — one or two codons of
difference between families, which is ordinary biology, not a truncation. `refinement.coord_shift_min_delta_nt` is the floor that keeps those
out of the repair queue.

**`intergenic_regions.tsv`** — every gap between features, with length and
`AT_percent`. This is the table that cross-checks the control region.

**`diagnostic_summary.md`** is the readable version of all of the above: feature
counts, the flagged CDS table, how many boundaries matched exactly, how many were
corroborated by a neighbour, and the largest intergenic region.

## 07_final_molecule

`final_molecule.gb` and `.fasta` are the deliverable, with the explicit circular
mitochondrial annotation, the `transl_table` from `project.genetic_code` and the
GenBank division from `project.gb_division`.

`final_molecule_report.md` is the summary sheet: length, topology, division,
genetic code, feature counts, and the control region it annotated.
`final_molecule_feature_inventory.tsv` is one row per feature of the final
molecule, with a `qualifiers_summary` that preserves provenance notes.
`at_rich_region.tsv` gives the control region alone: `start`, `end`, `length`,
`at_percent`, `wraps_around_origin`.

### Check the control region against the intergenic table

The control region is the one annotation in this step that fails quietly. From
the amphibian sample run:

```
# 07_final_molecule/at_rich_region.tsv
start  end    length  at_percent  wraps_around_origin
20391  20394  4       25.0        no
```

A 4 bp "control region" at 25% A+T is not one. The reason is in
`intergenic_regions.tsv` from the same run:

```
start  end    length  AT_percent  upstream_feature  downstream_feature
9852   16486  6635    74.2        CDS:CYTB          tRNA:tRNA-Leu
```

The real region is the 6635 bp gap at 74.2% A+T, between CYTB and tRNA-Leu.

What went wrong is `refinement.control_region_flanks`, set to the Hymenoptera
pair `tRNA-Ile` + `tRNA-Gln` (the default at the time). Both tRNAs exist in a frog too — but in
the vertebrate IQM cluster, where tRNA-Ile ends at 20465 and tRNA-Gln starts at
20465, no gap between them at all. With no clean gap to take, the search falls
back to its single-anchor rule (the largest gap within 10 bp of one of the two
tRNAs) and lands on the 4 bp gap just before tRNA-Ile. Because an anchor matched,
`confidence` is recorded as `high`.

That is the failure mode to watch for: in the wrong taxon this does not fail, it
answers confidently about the wrong place. Set the pair for your group
(vertebrates: `tRNA-Pro`, `tRNA-Phe`), or set the list to `[]` to leave only the
A+T scan — and either way compare `at_rich_region.tsv` against
`intergenic_regions.tsv` before trusting the annotation.
