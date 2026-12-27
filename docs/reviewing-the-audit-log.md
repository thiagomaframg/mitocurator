# Reviewing the audit log

`05_local_consensus/audit_log.jsonl` is the file the curation actually happens
in. One JSON object per gene per run: what was wrong, what the reads said, what
the candidate came out as, which gate decided, and the exact commands that
produced all of it.

This page is about the one task the pipeline cannot do for you — deciding which
candidates deserve to be written into the molecule.

All the numbers below are from real runs on amphibian and fish samples.

## One entry, field by field

The parts of an entry and what each one is about:

<p align="center">
  <img src="img/audit-log-entry.png" width="100%"
       alt="Excerpt of one audit-log entry, the repair of ND5, with its fields grouped by colour: what was found (problem), evidence from the reads (read counts, stop codons before and after, thresholds, two-base sites), gate measurements (identities, length budget, overlap with other genes, splice coordinates), candidate (id, sequence, length, stops, FASTA path), decision (action) and provenance (tool versions, command lines, MitoCurator version).">
</p>

<p align="center">
  <sub>Excerpt of the entry for ND5 of <i>Gaidropsarus vulgaris</i>, repaired from HiFi reads. The error, one inserted base, was introduced on purpose for the benchmark. Ellipses mark omitted fields and shortened values.</sub>
</p>

Another entry, with more of its fields, as text:

```json
{
  "timestamp": "2026-11-11T01:07:43",
  "gene": "ND1",
  "problem": "COORD_SHIFT",
  "evidence": {
    "type": "reads_tblastn_mafft_consensus",
    "region": ".:3553-4913",
    "problem_reason": "COORD_SHIFT",
    "stop_codons_before": 0, "stop_codons_after": 0,

    "reads_fetched_from_bam": 1203,
    "reads_with_tblastn_hit": 603,
    "reads_passing_stop_filter": 498,
    "reads_used_in_mafft": 498,
    "reads_discarded_low_pident": 133,
    "pident_cutoff_method": "config_floor",
    "reads_pident_cutoff": 75.0,
    "min_depth": 3,
    "consensus_n_fraction": 0.0021,

    "anchor_method": "tblastn_ref_protein",
    "assembly_coords_confirmed": true,
    "splice_coords": ".:3753-4713:+",
    "excised_span_nt": 960,
    "inserted_length_nt": 960,
    "length_delta_nt": 0,
    "length_budget_ratio": 1.0,
    "length_budget_exceeded": false,

    "scaffold_identity_pct": 99.8,
    "ref_protein_identity_pct": 83.4,
    "ref_protein_coverage_pct": 100.0,

    "rna_neighbour_5prime": "tRNA-Leu2:3753", "rna_gap_5prime_nt": 0,
    "rna_neighbour_3prime": "tRNA-Ile:4714",  "rna_gap_3prime_nt": 1,
    "rna_nested_in_gene": null,
    "rna_boundary_conflict": false,
    "rna_boundary_snap_nt": 0,
    "source": "reads_recovery"
  },
  "candidate": {
    "length_nt": 960, "length_aa": 319,
    "internal_stops": 0, "terminal_stop": "no",
    "fasta_path": ".../05_local_consensus/ND1/ND1_candidate.fa"
  },
  "action": "SUGGEST",
  "tools": { "minimap2": "2.26-r1175", "samtools": "1.16.1",
             "tblastn": "2.12.0+", "mafft": "v7.490 (2021/Oct/30)",
             "pysam": "0.24.0", "biopython": "1.87" },
  "commands": ["tblastn -query …", "minimap2 -t 16 -ax sr …", "…"],
  "mitocurator_version": "0.1.0-dev"
}
```

### `problem` names the trigger

`problem` is the reason the refinement step sent this gene to local_consensus,
one value per trigger:

| | |
|---|---|
| `INTERNAL_STOP` | the annotated CDS translated with internal stops |
| `COORD_SHIFT` | the annotated boundaries disagree with tblastn of the reference protein, on the same locus and strand |
| `INCOMPLETE_LENGTH` | the CDS is shorter than `completeness_min_ratio` of the reference |
| `INCOMPLETE_COVERAGE` | the CDS covers less than `completeness_min_cov` of the reference protein |
| `AMBIGUOUS_BASES` | the CDS holds a base outside ACGT |
| `GENE_ABSENT` | the gene is not in the annotation at all — the candidate came from `missing_gene_candidates.tsv` |
| `TERMINAL_STOP_READS` | not a refinement trigger: the reads, checked at the 3' end of every CDS after the repairs, disagree with the assembly there by an indel that gives the gene a complete stop — see below |
| `TRUNCATED_STOP_UNANNOTATED` | not a refinement trigger: after the repairs, a CDS with no stop codon and only T or TA before the next RNA — see below |

`evidence.problem_reason` is the same value, and is `null` for `GENE_ABSENT`
(a row from `missing_gene_candidates.tsv` has no such column). It is also only
written on entries that got as far as building a candidate, whereas `problem` is
on every entry, so for an early exit — `REJECTED_NO_BOUNDARY_FIT`,
`SKIPPED_NO_READS_IN_BAM` — `problem` is the only place the trigger appears.

**Logs written before 2026-11-11 use a different vocabulary**. There `problem` was
derived from the stop count alone and had two values: `PROBLEM_INTERNAL_STOP`
when the CDS had internal stops, and `MISSING` for everything else. `MISSING` in
such a log does **not** mean the gene was missing — of the 80 entries in those
three logs, the 70 that got as far as building a candidate all read
`problem: "MISSING"` with `problem_reason: "COORD_SHIFT"`, i.e. annotated genes
with a shifted boundary. In a log of that vintage read
`evidence.problem_reason`, and on the 9 early exits the trigger was not recorded
at all. The two vocabularies do not line up, so a log from before and a log from
after cannot be compared on this field.

### The read funnel

`reads_fetched_from_bam` → `reads_with_tblastn_hit` → `reads_passing_stop_filter`
→ `reads_used_in_mafft`. Each step is a filter, and where the number collapses
tells you what the evidence really was:

- a big drop at `reads_with_tblastn_hit` means most reads mapped to the region but
  do not look like this protein — repeats, or the wrong locus;
- a drop at `reads_passing_stop_filter` is the per-read coding-integrity filter
  (`max_stops_in_read`). At 5% error, 0 tolerated stops discards about 68% of ONT
  reads and about 2% of HiFi or Illumina reads, so for ONT consider 1;
- `reads_used_in_mafft` is capped by `mafft_max_reads` (default 500), and the
  subsample is random with a fixed seed — not chosen by where each read sits
  along the gene.

`read_selection: "mapping"` marks a gene whose Illumina reads were chosen by where they
map ([configuration](configuration.md#mapping-and-the-read-filters)). The two middle
filters did not run, so `reads_with_tblastn_hit` and `reads_passing_stop_filter` are
null and there is no identity cutoff. `n_runs_filled` lists the runs of Ns the reads
crossed: `region_pos` is the 0-based position in the region before any run was filled,
`run_nt` the Ns written in the assembly and `filled_nt` the bases found. When the two
lengths differ, the assembly had the wrong size for the gap, and the change of length is
worth checking.

`pident_cutoff_method` says how the NUMT filter drew its line:

| | |
|---|---|
| `density_valley` | a valley between the two identity peaks was found and used |
| `config_floor` | no usable valley; `min_read_pident` was used |

`pident_valleys_rejected` lists valleys that were found and thrown out for
leaving too little of the protein covered — e.g. `{"cutoff": 90.0,
"coverage_frac": 0.639}`. That floor exists because of a real failure: with 150
bp reads, a 45 aa stretch of a conserved protein matches the reference at 100% by
chance, the top of the distribution fills with short perfect hits, and the scan
mistakes that spike for the mitochondrial population. In COX1 of this very sample
that discarded 1042 of 1079 reads and left 20.6% of the protein covered.

`numt_suspected: true` means the two populations were far enough apart to look
like a nuclear copy alongside the organellar one. It is information, not a
verdict.

### Where the candidate would go

`anchor_method` is how the gene's position in the assembly was established:
`tblastn_ref_protein` (the reference protein hit the molecule) or `blastn_candidate`
(it did not, so the read-derived candidate was blasted back onto the assembly).
`assembly_coords_confirmed: false` means neither worked — the candidate exists but
there is nowhere to put it, and the action will be `REJECTED_NO_ANCHOR_IN_ASSEMBLY`.

An anchor can also be confirmed in the wrong place. When the gene is absent from the
assembly, the reference protein may still hit a paralog well enough (ND4 on ND5, ND4
on ND2), and the splice would write the recovered gene over that one.
`other_cds_in_splice` names the other gene's CDS that the span covers most, with the
overlap in nt, and `other_cds_fraction` is that overlap as a share of the span. Above
0.5 the action is `REJECTED_ANCHOR_ON_OTHER_GENE`; real neighbours share a few
nucleotides at most (ATP8/ATP6).

`splice_coords` is the span that would be rewritten, in the molecule as it came in.
`record_splice_coords` is the same stretch in the molecule as the splice found it,
after the genes applied before it had changed lengths; the two are equal when no
earlier splice lies upstream. `excised_span_nt` against
`inserted_length_nt` is the **length budget**: a repair that inserts far more than
it removes is probably duplicating coding sequence. `length_budget_exceeded: true`
is a flag, not a refusal — the candidate is still applied and the excess recorded,
so this is one of the fields you have to read yourself.

`splice_footprint` says where `splice_coords` came from. Each end of the candidate
is placed on its own near the anchor (recorded as `anchor_span`): by its 20 nt
when they occur exactly once, otherwise by aligning its 40 nt, accepted with at
most 8 edits and a next best placement at least 3 edits worse. An end found by
alignment is then settled with up to 15 nt of the consensus beyond it: the splice
cuts where the candidate ends and that flank starts, so a stop or start the
assembly lost shows as missing instead of taking the neighbouring bases with it.
An end that alignment cannot place (an N stretch across it) is placed by those 15
nt alone, when they occur exactly once near the anchor's end.
`candidate_ends`: both ends found exactly. `candidate_ends_aligned`: both placed,
at least one by alignment — check `scaffold_identity_pct`, since a divergent
assembly is the usual reason. `candidate_ends_flank`: both placed, at least one by
the flank alone; the candidate's own end was not recognised in the assembly.
`one_end_anchored`: one end could not be placed and
stays on the anchor. `anchor_span`: neither could. In the last two, compare
`excised_span_nt` with `inserted_length_nt` yourself: the splice may delete or
duplicate the bases between the two.

The candidate may end past the reference protein. The reads are cut 5 codons wider
on each side, and a candidate without a stop runs on to the first one the
consensus has within that margin; `candidate_codons_past_scan_window` counts the
sense codons added this way, and `worse_by_reference` judges coverage without
them. A stop that an RNA on the gene's strand claims, leaving T or TA before it,
is cut back to what is left. If the RNA leaves nothing before it, a stop added this
way is dropped with its codons and the candidate ends as the boundary scan found
it (T or TA are then added from the assembly); a stop the scan itself found stays.
An RNA missing from the annotation cannot claim anything, and the CDS then runs
into it.

On a circular molecule an end can fall past the end of the linear sequence (a gene
across the origin). The consensus is then cut where the sequence ends and scanned
again, so the CDS comes out shorter than the gene; when no window fits, the action
is `REJECTED_CROSSES_ORIGIN`. A splice never writes across the origin. A gene the
origin splits is dealt with before refinement, which moves the origin off it
(`02_rotation/before_refinement/origin_moved.tsv`, see [`outputs.md`](outputs.md));
coordinates in the log are then those of the moved molecule.

### The RNA neighbourhood

tRNAs and rRNAs are annotated by a different tool than the CDS, so they are
independent evidence about where a CDS ends.

- `rna_gap_5prime_nt` / `rna_gap_3prime_nt` of 0 or 1 mean the candidate ends
  exactly where its neighbour begins — the strongest corroboration available.
- `rna_nested_in_gene` names a tRNA predicted *inside* the span. Sometimes that
  is a spurious prediction; sometimes the gene is wrong.
- `rna_boundary_conflict: true` means the span runs into a neighbour.
- `rna_boundary_snap_nt` is how far the window was slid to get out of one. The
  slide only happens when neither end could be placed
  (`splice_footprint: anchor_span`). Where the reads have placed an end of the
  gene, the window stays and the overlap is left as
  `rna_boundary_conflict: true` — the RNA prediction is the one to check.

### The three identities, which answer different questions

- `ref_protein_identity_pct` / `ref_protein_coverage_pct` — candidate against the
  **reference protein**. Low identity here can just mean a divergent reference.
  `min_identity_pct` (default 70) is the gate.
- `annotated_protein_identity_pct` / `annotated_protein_coverage_pct` — the
  **annotated CDS** the candidate would replace, against that same reference
  protein. The pair exists so the two can be compared on one scale, and it is
  written on every entry, not only on rejections: it is what makes an accepted
  candidate auditable, because the log says what it was better than.
  `annotated_terminal_stop` says whether that CDS ended in a stop codon.
- `scaffold_identity_pct` — candidate against the **stretch of assembly it would
  replace**. This one is about your own data: a correct scaffold gives ~98–100%,
  because the candidate differs from the assembly only by the error being
  repaired. Anything much lower means the reads and the assembly are not the same
  molecule.

### Not worse than what is already there

`REJECTED_WORSE_THAN_ANNOTATION` is the gate every other one misses. The rest
judge the candidate on its own: internal stops, Ns, identity against the
reference, an anchor in the assembly. A candidate can pass all of them and still
be a step backwards, because nothing compares it with the CDS it is about to
overwrite. In COX3 of a fish sample that is exactly what happened: the reference
protein covered the annotated gene at 98.9%, the candidate came out at 87.4%
identity and 88.9% coverage, having lost the first 29 codons — the read pool at
that locus was a nuclear copy.

Two independent rulers, either of which rejects:

- `worse_by_reference` — against the same reference protein, identity may not
  fall, and coverage may not move further from 100%. Coverage is compared as a
  **distance** from 100%, not raw: an annotation that runs past the end of the
  reference protein reaches 101.7%, and in the raw value that would look better
  than the 100.0% of the candidate correcting that very overrun.
- `drops_terminal_stop` — a candidate that **shortens** the annotation may not
  discard the stop codon the annotation had. This is the ruler the reference
  cannot provide: a reference cut short would make a candidate cut short look
  right. The shortening condition is what separates this from a legitimate
  repair: when the candidate is **longer**, the annotation's stop was premature
  and running through it is the fix (ND4 of one fish sample, 393 → 459 aa; ND5 of
  another, 591 → 607). Shortening is counted in **sense codons**: a candidate
  with the same sense codons as the annotation, missing only its stop, does not
  shorten it and passes — the usual shape of a repaired internal stop, because
  the consensus tends to end at the last sense codon.

  That stop is put back. Usually the reads give it (see above). When the candidate
  still ends without one, its 3′ end was placed in the assembly and the three bases
  right after it are a stop that does not reach into an RNA, they join the
  candidate and the splice window. The entry records them in
  `candidate_stop_from_assembly`: they come from the assembly, not from the reads'
  vote. When the candidate carries a stop but its 3′ end stayed on the anchor,
  which stops just short of the assembly's own stop, that codon goes into the
  splice window, so that it is not left beside the new one.

  A **truncated stop counts as a stop.** When the consensus ends on the last
  sense codon and exactly `T` or `TA` is left in the assembly before the next
  RNA, those bases are the gene's stop, completed by polyadenylation: they join
  the candidate and the splice window, and the entry records
  `candidate_incomplete_stop` and `terminal_stop: "incomplete (T)"`. This is
  COX2 of both fish samples: the annotation reads 14 nt into
  tRNA-Lys to reach a full TAA (705 nt), the candidate stops at the T against
  the tRNA (691 nt), as the reference does. An earlier version of
  this page read it the other way round — the TAA as the real stop and the
  reference as truncated — which contradicts the rule that a CDS does not cross
  a tRNA; that version refused the right candidate.

One exemption: a gene with no annotated CDS at all — ATP8 and ND2 of a
stingless bee, absent from the initial consensus — has nothing to be compared
against, and that is recovery, not replacement. An annotation **with** an
internal stop is not exempt. The stop already costs it identity, so a true repair
beats it with room to spare (in the 13 genes of that bee, annotations at
28–89% against candidates at 93–100%); exempting that case would instead open a
hole, letting a gene whose read pool is a nuclear copy through unmeasured, which
is the one thing this gate exists to stop.

### `action` — who decided, and why

Evaluated in this order; the first one that matches wins:

| | |
|---|---|
| `REJECTED_STOPS_REMAIN` | the candidate still translates with internal stops |
| `REJECTED_LOW_COVERAGE` | inside the candidate, `evidence.unsupported_nt` bases of the assembly have fewer than `min_depth` reads with a base — the consensus writes `N` there rather than a deletion |
| `REJECTED_HIGH_N` | `consensus_n_fraction` above `max_n_fraction` |
| `REJECTED_LOW_IDENTITY` | `ref_protein_identity_pct` below `min_identity_pct` |
| `REJECTED_NO_ANCHOR_IN_ASSEMBLY` | valid candidate, no place in the assembly to put it |
| `REJECTED_ANCHOR_ON_OTHER_GENE` | the anchor lies on another gene's CDS (`other_cds_fraction` above 0.5): a paralog, usually because the gene is absent from the assembly |
| `REJECTED_WORSE_THAN_ANNOTATION` | the candidate is worse than the CDS it would replace — see below |
| `REJECTED_INVALID_ENDS` | `COORD_SHIFT` only: `evidence.invalid_ends` names the end without a start codon (`5'`) or without a stop or truncated `T`/`TA` (`3'`). The boundaries come from reference homology, so a CDS that does not begin and end like a gene does not replace the annotation |
| `REJECTED_BREAKS_NEIGHBOUR` | `apply` only: the splice would give another CDS a new internal stop, a lost stop codon or a shifted frame, or leave a CDS or RNA with no bases — `evidence.neighbour_regression` says which. In `suggest` the same finding is recorded and the candidate stays `SUGGEST` |
| `REJECTED_CROSSES_ORIGIN` | the gene runs past the end of the linear sequence and no shorter window fits inside it |
| `REJECTED_READS_DISAGREE` | racon candidates only (`consensus_candidate`): somewhere the candidate differs from the molecule, half of the reads or fewer are on its side — `evidence.read_support` has the counts |
| `NOT_SELECTED` | `apply` mode, and this gene is not in `apply_genes` |
| `NOT_APPROVED` | `apply` mode, and this candidate's `candidate_id` is not in `approved_candidates` |
| `APPLIED` | passed everything, and the mode is `apply` |
| `SUGGEST` | passed everything, and the mode is `suggest` |

Earlier exits, before a candidate exists at all:

| | |
|---|---|
| `SKIPPED_NO_REFERENCE` | no reference protein for this gene |
| `SKIPPED_NO_READS` / `SKIPPED_NO_READS_IN_BAM` | no reads configured, or none mapped to the region |
| `SKIPPED_NO_RACON_SEGMENT` | `consensus_candidate` is on and no stretch of the racon consensus matches the region |
| `SKIPPED_NO_READS_PASS_FILTER` / `SKIPPED_NO_TBLASTN_HIT_IN_READS` | reads mapped but none survived the screens |
| `SKIPPED_NO_CONSENSUS` | the alignment produced no consensus |
| `REJECTED_NO_BOUNDARY_FIT` | no start/stop boundary fits in the ±`shift_nt` window |
| `REJECTED_NO_READ_EVIDENCE` | nothing in the reads supports the change |

And two entries that are about the molecule, not a gene. Both have
`action: "DIAGNOSE_ONLY"` and name themselves in `problem` instead:

| `gene` / `problem` | |
|---|---|
| `(molecule)` / `TWO_BASE_SITES` | positions where the reads split between two bases, in every run with reads |
| `(scaffold)` / `SCAFFOLD_MISMATCH` | candidates and assembly too divergent across several genes |
| `(molecule)` / `APPLIED_CDS_HAS_INTERNAL_STOP` | after applying, a CDS in the molecule still has internal stops |

`DIAGNOSE_ONLY` means they report and decide nothing. Which is exactly why you
have to read them.

### `TWO_BASE_SITES`: positions where the reads have two bases

The reads are mapped to the whole molecule as it entered the step, and every position
with `min_depth` reads or more is examined, inside or outside the genes under repair.
A site is listed when the second base is in at least 20% of the reads and in 3 or more,
and the two bases together make 90% of them. Bases below quality 20 do not count, and
a read pair counts once; the strand counts are per read. `positions_scanned` says how
much of the molecule had enough reads: a low number means little was examined. Above a
mean depth of 2,000 a fixed subset of the reads is used (`reads_fraction_used`).

The reads show the mixture, not its cause. It can be heteroplasmy, a nuclear copy
(NUMT), more than one individual or contamination, and nothing here tells them apart.

Each site has `position` (1-based, `refined.gb`, plus strand), `input_base`, the two
bases with their counts, `minor_fraction`, `major_strands` and `minor_strands`
(forward, reverse), and `features`: the genes there and, in a CDS, the codon and the
residue each base gives. `suspect` is empty for a reliable site, or says why not:

| `suspect` | |
|---|---|
| `one_strand` | the second base is on one strand only, and the other base is not (Fisher, p < 0.01) |
| `divergent_reads` | the reads of the two bases differ from the molecule by amounts more than 1 percentage point apart |
| `clipped_reads` | the fractions of reads cut short by 10 nt or more are over 0.5 apart |
| `repeat` | a 31-mer within 150 nt occurs elsewhere in the molecule, so copies mix |

Suspect is not false. A second individual, or a second haplotype, more than 1% away
from the first also comes out as `divergent_reads`, and a real variant inside a repeat
as `repeat`. The limits were set on 18 amphibian runs, one snake and one bumblebee,
without independent validation.

The scan changes no consensus and no decision. An entry with a candidate also has:

- `molecule_two_base_sites`: the sites under its splice, with `candidate_base` and
  `written_base`. They differ where the input's ambiguity code is kept
  ([`approved_two_base_sites`](configuration.md#approved_two_base_sites--ambiguity-codes-and-positions-with-two-bases)).
- `two_base_sites`: the same limits on the columns of the gene's own consensus, in
  candidate coordinates, with what the consensus `called` (`N` below `maj_freq`). It
  uses other reads and no quality filter, so the counts differ a little. Logs from
  before this name have `heteroplasmic_sites`, which listed the `N` columns only.

### `TERMINAL_STOP_READS`: a base lost from the stop codon

A gene whose stop codon lost a base in the assembly reads cleanly and ends in what
looks like an incomplete stop — T or TA, completed by polyadenylation, is ordinary
in mitochondria — so no trigger above fires, and the consensus cannot restore it
(its fragments end at the last codon). After the repairs, every CDS's 3' end is
checked against the reads, over a window of 30 nt inside the gene and 12 after it:

| field | |
|---|---|
| `assembly_window` / `reads_window` | the assembly over the window, and the reads' sequence the edit takes (see below) |
| `reads_supporting_cds` / `reads_spanning` | reads whose sequence gives the gene the new CDS, out of those aligned across the whole window |
| `reads_supporting` | reads carrying `reads_window` exactly |
| `length_delta_nt` | the indel; a substitution never produces an entry |
| `old_cds_end`, `old_length_nt` | how the annotation ended the gene |
| `splice_coords` | the stretch the new CDS replaces |

Each read votes for the CDS its sequence over the window gives, from the gene's
start to the first stop, so what lies past the stop does not split the vote — a
repeat after the stop whose length varies among the reads, as the (TA)n after
*B. terrestris* ND5. An entry is written only when that CDS has at least
`maj_freq` of `min_depth` or more reads, and the edit is the commonest sequence
among them that leaves every base after the stop as it was, and it must be on
both strands. A real incomplete stop gives no
entry: the reads carry the same T or TA. `SKIPPED_ACROSS_ORIGIN` means the edit
itself would straddle the origin of the linear record, which a splice cannot
express; the gene is left as it was.

### `TRUNCATED_STOP_UNANNOTATED`: a stop the annotation left out

An annotator can end a gene on its last sense codon and leave the `T` or `TA` that
completes the stop outside it. Nothing above looks at that: the translation is
clean and the boundary is one or two bases short. After the repairs and the read
check, every CDS with no stop codon whose next bases are exactly `T` or `TA` up to
an RNA takes them. No base changes and no reads are involved:

| field | |
|---|---|
| `added_nt` | `T` or `TA`, in the gene's direction |
| `neighbour` | the RNA that starts right after them |
| `old_coords` / `new_coords` | 0-based, half-open, with the strand |
| `old_cds_end`, `old_length_nt` | how the annotation ended the gene |

It follows `mode` like any candidate: written only in `apply` (and only for the
genes in `apply_genes`, when set); the final molecule then carries
`/transl_except` on it. A CDS is left alone when a complete stop follows it, when
its 3' end is declared partial or crosses the origin, when the read check reported
it, or, in `suggest`, when it already has a candidate waiting. What it cannot tell:
whether the CDS is truncated for another reason and merely happens to end one or
two bases from an RNA — look at the neighbour and at the length against the
reference.

### `INTERNAL_STOP` with `evidence.type: start_past_upstream_stop`: an early start

The annotator can start a gene a few codons early, on a start codon upstream of a
real stop; MitoFinder does this with *A. mellifera* ND4. The gene then has an
internal stop no repair from the reads can remove. When every internal stop lies
before the codon where the best tblastn hit of the reference protein begins, in its
frame, the gene is given the first start codon of `project.genetic_code` after the
last of them, no further than the hit's start. The codons from that start to the hit
must hold all but 15 of the reference residues that precede the hit: a frameshift
upstream of the stop leaves many more unaccounted for, and the reads cannot tell it
from an early start, because the bases from the stop to the new start are right.
Only the CDS coordinates change; the sequence is not touched.

| field | |
|---|---|
| `old_coords` / `new_coords` | the CDS before and after; `trimmed_nt` is the difference |
| `upstream_stop_codon_offset_nt` | where the last stop lay in the old CDS |
| `new_start_codon` | the codon the gene now starts on |
| `assembly_window` / `reads_window` | the molecule from that stop to the new start codon |
| `reads_supporting` / `reads_spanning` | reads carrying that stretch exactly, out of those across it |

It needs `maj_freq` of `min_depth` or more reads to carry the assembly's sequence
over that stretch, on both strands — the stop is real, not an error of the
assembly. Otherwise the gene goes on to the repair from the reads as before.

## Deciding what to approve

Before the per-gene questions, one at the molecule level.

### 0. Is there a `SCAFFOLD_MISMATCH` entry?

If there is, start there. From the amphibian sample:

```json
{
  "gene": "(scaffold)", "problem": "SCAFFOLD_MISMATCH",
  "evidence": {
    "genes_measured": 7,
    "scaffold_identity_median_pct": 97.6,
    "scaffold_identity_min_pct": 83.6,
    "scaffold_min_identity_pct": 98.0,
    "per_gene": { "COX2": 100.0, "COX3": 100.0, "COX1": 99.0, "ND1": 97.6,
                  "ND3": 86.7, "ND4L": 84.2, "ATP6": 83.6 }
  },
  "action": "DIAGNOSE_ONLY"
}
```

Four genes sit at 97.6–100% and three at 83.6–86.7%. That split is the signature
of two different molecules in one dataset: for some genes the reads that were
selected are the ones the assembly came from, for others they are not. Approving
the candidates of the low group would graft one molecule's sequence into another's
scaffold. The high group may still be fine — this entry does not condemn the
whole run, it tells you which genes to look at gene by gene.

### 1. Does the candidate translate cleanly?

`candidate.internal_stops` must be 0. `terminal_stop` tells you whether the stop
codon is included, which is an annotation convention, not a defect — but if you
are comparing lengths against a reference, 3 nt of difference usually lives here.

### 2. Is the consensus actually determined?

`consensus_n_fraction`. The default gate is 5% (`max_n_fraction`), and 0.0021 —
two ambiguous bases in 960 nt — is a determined consensus. A candidate at 0.05
exactly is at the edge, and an N tail at the end of a gene is a different thing
from scattered Ns: it means the reads in the subsample thinned out there, not
that the position is polymorphic. Open the candidate FASTA and look at *where*
the Ns are before accepting a borderline one.

### 3. Does the length make sense?

`length_budget_ratio` near 1.0 means the repair replaces like with like.
`length_budget_exceeded: true` is not a rejection — read the entry and decide.

### 4. Is the assembly the right scaffold for this gene?

`scaffold_identity_pct`. Near 100% for a gene whose only problem is a frameshift
is what correct looks like. 84% is not a repair, it is a transplant.

### 5. Do the neighbours agree?

`rna_gap_5prime_nt` and `rna_gap_3prime_nt` of 0–1, with
`rna_boundary_conflict: false` and `rna_nested_in_gene: null`, mean an
independent annotator puts the boundaries where the candidate does.

## Four real entries

### Approve: ND1, an amphibian sample

```
problem_reason COORD_SHIFT   action SUGGEST
candidate      960 nt / 319 aa / 0 internal stops
n_fraction     0.0021        length_budget_ratio 1.0
scaffold_id    99.8%         ref identity 83.4% / coverage 100.0%
neighbours     tRNA-Leu2 at 0 nt, tRNA-Ile at 1 nt, no conflict
reads          1203 fetched → 603 hit → 498 past the stop filter → 498 in MAFFT
```

Everything points the same way: the gene is complete against the reference,
replaces an equal-length span, is 99.8% identical to the assembly it replaces,
and lands exactly between its two tRNAs. The annotation had it at 936 nt; the
reads say 960.

### Reject, and it was rejected: ND4L, an amphibian sample

```
action        REJECTED_HIGH_N        n_fraction 0.053  (gate: 0.05)
candidate     264 nt / 87 aa / 0 internal stops, no terminal stop
scaffold_id   84.2%
ref identity  54.0% / coverage 88.0%
reads         634 fetched → 63 hit → 37 past the stop filter
```

Rejected for Ns, but the N fraction is the least of it: 84.2% identity to the
assembly region puts this gene in the low group of the `SCAFFOLD_MISMATCH` entry
above, and 54% identity to the reference protein with 37 reads behind it is thin
evidence either way. Note `rna_boundary_snap_nt: 12` — the window had to slide
12 nt out of tRNA-Arg. Raising `max_n_fraction` to get this one through would be
answering the wrong question.

### Reject, and it was rejected: ND3, an amphibian sample

```
action        REJECTED_LOW_IDENTITY   ref identity 66.4%  (gate: 70.0)
candidate     294 nt / 97 aa / 0 internal stops
n_fraction    0.0                     scaffold_id 86.7%
reads         676 fetched → 145 hit → 131 past the stop filter → 131 in MAFFT
pident        config_floor at 75.0; valleys at 90% and 89% rejected
                (coverage_frac 0.639 both)
```

A clean consensus from 131 reads, no Ns, and still the wrong answer: 66.4%
against the reference and 86.7% against the assembly, the same low group again.
The rejected valleys are worth noting — two candidate cutoffs at 89–90% were
thrown out for leaving 64% of the protein covered, which is the NUMT filter
declining to pick between two populations.

### Look harder: COX1, an amphibian sample

```
action        REJECTED_NO_BOUNDARY_FIT
ref identity  20.6% / coverage 20.6%
pident        density_valley, cutoff 100.0
reads         2101 fetched → 37 hit → 37 past the stop filter
              1042 discarded as low pident, 658 as short HSP
numt_suspected true
```

The cutoff landed at 100.0% and threw away 1042 of 1079 reads, leaving 20.6% of
the protein. This is the short-read failure the coverage floor was added for, and
the entry shows it plainly: 37 reads is not a consensus for a 1554 nt gene. The
rejection is right, but the reason to record is the cutoff, not the boundary.

## From suggest to apply

`apply` has to be told what was reviewed: `local_consensus.apply_genes` (a list,
or `all`) and `local_consensus.approved_candidates`, the `candidate_id` of each
candidate you accepted. The `report_<organism>.html` of the `suggest` run writes both.

```yaml
local_consensus:
  mode: apply
  apply_genes: [ND4, ND2]
  approved_candidates: [c3f2a9c1b44de0a17, c9a0b51e2d7c4f860]
```

A gene left off is logged as `NOT_SELECTED`, a candidate that is not the reviewed
one as `NOT_APPROVED`; both are still built, measured and written to disk, so the
decision not to apply them is in the record like any other. See
[configuration](configuration.md) for `apply_without_review`.

What the list does **not** do is make a bad candidate good. When a candidate is
rejected on its merits rather than on your judgement, change the evidence or the
gates — not the mode, and not the list:

- tighten `local_consensus.min_identity_pct`, `max_n_fraction` or
  `scaffold_min_identity_pct` so the bad candidate is rejected on its own merits;
- set `refinement.find_coord_shift_candidates: false` to stop boundary-only
  repairs from entering the queue at all, or raise
  `refinement.coord_shift_min_delta_nt` to let the small deviations through
  untouched;
- give the step a better reference (`input.reference_gb`), which is usually what
  a low `ref_protein_identity_pct` across many genes is really telling you;
- or fix the input: a `SCAFFOLD_MISMATCH` is a message about the assembly and the
  read set, and no gate setting makes it go away.

After an `apply` run, check two things: the `APPLIED` entries in the log, and
whether a `(molecule)` entry with `APPLIED_CDS_HAS_INTERNAL_STOP` appeared.

## Reading the log from the shell

The log accumulates across runs, so almost every query starts by taking the last
entry per gene.

```bash
jq -r '[.timestamp, .gene, .problem, .action] | @tsv' audit_log.jsonl
```

```bash
jq -s 'group_by(.gene) | map(max_by(.timestamp)) | .[] | [.gene, .action, .candidate.length_nt, .evidence.consensus_n_fraction, .evidence.scaffold_identity_pct, .evidence.ref_protein_identity_pct] | @tsv' -r audit_log.jsonl
```

```bash
jq -s 'group_by(.gene) | map(max_by(.timestamp)) | map(select(.action == "SUGGEST")) | .[] | select(.evidence.scaffold_identity_pct < 95 or .evidence.length_budget_exceeded or .evidence.rna_boundary_conflict) | .gene' -r audit_log.jsonl
```

The last one is the short list: candidates that passed every gate and still want
a human to look at them.

```bash
jq -r 'select(.gene == "ND1") | .commands[]' audit_log.jsonl | tail -6
```

Every entry carries the commands that produced it and the versions of the tools
that ran them, so any number above can be reproduced from the log alone.
