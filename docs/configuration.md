# Configuration

MitoCurator reads one YAML file, given with `--config`. It does not have to be
complete: the versioned defaults in
[`mitocurator/assets/default_params.yaml`](../mitocurator/assets/default_params.yaml)
are loaded first and your file is merged on top of them, key by key. Anything you
declare wins; anything you leave out comes from the asset.

The merge recurses into nested blocks, so declaring `local_consensus.mode` does
not wipe out the other `local_consensus` keys. Lists are replaced, not
concatenated — `control_region_flanks: []` turns flank detection off — and an
explicit `null` replaces a default too.

**All paths must be absolute.** The pipeline creates subdirectories and calls
external tools from other working directories.

Start from [`examples/minimal.yaml`](../examples/minimal.yaml) and come back here
for anything you want to change. This page documents every parameter, including
the measurement behind each chosen default.

---

## What has no default, and why

These are the keys the asset deliberately leaves out. Their absence is the
signal, so giving them a default would hide a real problem.

| Key | What happens without it |
|---|---|
| `input.mitogenome` | the run stops immediately — there is nothing to curate |
| `project.genetic_code` | steps that can assume read 5 (invertebrate mitochondrial); the final step **stops** with an explicit error rather than guess |
| `project.gb_division` | the final step stops: `INV`, `VRT`, `MAM`, `PLN`… goes on the GenBank `LOCUS` line |
| `input.reference_gb` | diagnosis runs, but every reference-based step is skipped and logged — the reference proteins are what locates each gene and what every candidate is measured against |
| `output.outdir` | falls back to `./<project.name>/` |
| `project.rotate_to` | rotation is skipped with a message; the rest of the run continues |
| `project.organism` | the final GenBank says `Unknown organism` |
| `tools.mitfi_jar` | the tRNA re-annotation step is skipped with a warning. MiTFi is a jar, and there is no canonical path for a jar |
| `polish.assembly_fasta`, `polish.hifi.reads`, `polish.illumina.r1`/`r2` | the optional polish step does not run |
| the read paths under `reads` | the repair step has no evidence and logs `SKIPPED_NO_READS` |
| `local_consensus.apply_genes`, `local_consensus.approved_candidates` | `apply` refuses to start: it writes only what was listed and reviewed |

---

## `project`

```yaml
project:
  name: mitocurator_run       # default
  organism: "Genus species"
  topology: circular          # default; circular | linear | unknown
  genetic_code: 5             # no default in the final step — declare it
  gb_division: INV            # no default — declare it
  rotate_to: COX1
  rotate_to_strand: as_is     # default; as_is | forward
```

`genetic_code` is the only place the taxon enters the pipeline; nothing else is
taxon-specific. 5 is the invertebrate mitochondrial code, 2 the vertebrate one.

`rotate_to` names any gene in the annotation — CDS, rRNA or tRNA. Gene names are
normalised before matching, so `COI` and `COX1` are the same thing, as are `cob`
and `CYTB`.

`rotate_to_strand` decides what happens when that gene is on the **− strand**,
and only then: for a gene on the + strand the two modes give the same molecule.

| | |
|---|---|
| `as_is` *(default)* | cut at the gene's lowest coordinate, leaving the molecule's orientation alone. The molecule then starts at the gene's **last** codon |
| `forward` | reverse-complement the whole molecule before cutting, so it starts at the gene's **first** codon |

`as_is` is the default because it is what the step already did, and because it
changes nothing about the sequence other than where it is cut. But it is almost
never what you want for a − strand gene: rotating to ND6 in a vertebrate, or to a
tRNA, silently produces a molecule that begins at the end of the gene you named.
`02_rotation/rotation_report.tsv` records `strand`, `strand_mode` and
`molecule_reverse_complemented`, and the output description carries
`[reverse complemented]`, so the choice is on the record either way.

## `input` and `output`

```yaml
input:
  mitogenome: /absolute/path/to/annotated_assembly.gb
  reference_gb: /absolute/path/to/reference_mitogenome.gb

output:
  outdir: /absolute/path/to/mitocurator_output
  step_dirs:                        # defaults
    polish: 01_polish
    local_consensus: 05_local_consensus
    final_molecule: 07_final_molecule
```

`input.mitogenome` is a GenBank from an annotator — MitoFinder, MITOS2, MitoZ.
MitoCurator does not annotate; it starts where the annotator stops.

The numeric prefixes identify steps, not the execution order. See
[outputs.md](outputs.md).

### Getting a reference: `mitocurator fetch-reference`

```bash
mitocurator fetch-reference --taxon "Apis mellifera" --out refs/ref.gb --email you@example.org
```

`--taxon` takes a scientific name or an NCBI TaxID. The lineage is climbed from
the taxon itself towards the root; at each node NCBI nucleotide is searched for
complete mitochondrial genomes (`"complete genome"[Title]`, not `UNVERIFIED`),
RefSeq first, up to 10 per node. The first record whose 13 protein-coding genes
are all present, none partial (`<`/`>`) and none with an internal stop under the
record's own `/transl_table`, is written to `--out` exactly as NCBI served it.
`--genetic-code` is only used for a CDS whose record has no `/transl_table`.

**A gene missing from a whole lineage.** Nematodes have no ATP8 (nor do some
bivalves and flatworms); requiring all 13 sent *Caenorhabditis elegans* to a
termite. When no record at a node has all 13, a record whose only problem is
absent genes is accepted if the absence is **shared**: at least two records that
annotate some protein-coding gene were inspected, and none of them annotates
that gene at all — not even partial or with a stop. Records deposited without
any CDS (WGS contigs) are refused and do not count. All records inspected lie inside the current node, so the absence
is a property of the clade; a lone record that left ND2 out is still refused. A
record with all 13 at the same node is always preferred. Partial genes and
internal stops are never accepted. The provenance records `absent_genes` and
`records_inspected`.

Next to it, `<out>.provenance.json` records the query, the node and rank where
the record was found, its accession.version, the search term, the date, and
every closer record refused with the reason. Point `input.reference_gb` at the
file; `run` itself never goes to the network.

The expected CDS set follows the reference: a protein-coding gene that
`input.reference_gb` does not annotate is reported `NOT_IN_REFERENCE` in
`04_refinement/expected_gene_set.tsv` and is not searched for or repaired. With
no reference, all 13 are expected. A reference that omits a gene by annotation
error therefore hides that gene's absence in the sample — check `absent_genes`
in the provenance, or the reference itself if you supplied it by hand.

What it does not decide for you:

- **Within a node the choice is not ranked by distance.** Climbing to a family
  takes the first valid record in the family, RefSeq first — not the genus
  closest to yours. For a frog of *Chiasmocleis*, whose congeneric mitogenome
  (MG020774.1) is partial and lacks CYTB, it climbed to Microhylidae and took a
  *Kalophrynus*. `found_at_rank` says how far it went; above genus, look at what
  it picked.
- **One record, all 13 genes (or a shared absence).** A partial congener that would be the better
  reference for 12 of them is refused as a whole. Combining records per gene is
  still done by hand, in one GenBank with several records (the last one carrying
  a gene wins; the report lists which).
- **Not by similarity to your sample**, on purpose: the gates measure the
  annotation and each candidate against the reference, and a reference chosen
  for resembling the annotation would bias that measurement.

NCBI asks Entrez clients for a contact e-mail (`--email`); an API key
(`--api-key` or `NCBI_API_KEY`) raises the request rate from 3 to 10 per second.

## `reads`

```yaml
reads:
  technology: hifi            # default; hifi | ont | clr | illumina
  hifi: /absolute/path/to/reads.fastq.gz
  # ont: …
  # clr: …
  # illumina_r1: …
  # illumina_r2: …
```

`technology` picks the minimap2 preset: `hifi` → `-ax map-hifi`, `ont` →
`-ax map-ont`, `clr` → `-ax map-pb`, `illumina` → `-ax sr`.

The reads are those of `technology`: the key of the same name, or `illumina_r1`
and `illumina_r2`, each of which may hold a list. A file that does not exist is an
error, and so is setting the key of a second technology: the two would be mapped
with one preset. A path under any other key is ignored, which looks exactly like
having no reads at all.

Trim the adapters from Illumina reads first. The pipeline uses only the aligned part
of each read, so leftover adapter does not reach the consensus, but a read that is
mostly adapter does not map and its depth is lost.

## `tools`

```yaml
tools:                        # defaults: each tool is looked up on PATH by name
  minimap2: minimap2
  samtools: samtools
  bcftools: bcftools
  blastn: blastn
  tblastn: tblastn
  blastp: blastp
  mafft: mafft
  seqkit: seqkit
  arwen: arwen
  mitfi_jar: /absolute/path/to/MitoFinder/mitfi/mitfi.jar   # no default

  mitofinder:
    enabled: false            # default
    mode: python_interpreter  # default; python_interpreter | conda_env | wrapper
    python2: /usr/bin/python2.7          # mode: python_interpreter
    script: /absolute/path/to/MitoFinder/mitofinder
    conda_executable: conda             # mode: conda_env
    conda_env: mitofinder_py2
    wrapper: /absolute/path/to/run_mitofinder.sh   # mode: wrapper
```

A value with no `/` in it is looked up on `PATH`; a value with a `/` is used as a
path and has to be an executable file. `check-tools` reports each one, and the
same value is what the run calls.

`arwen` is expected to be missing on most installs and MiTFi is preferred for
tRNAs anyway: ARWEN over-predicts them.

The `mitofinder` block is only used by `check-tools`. The `run` command does not
call MitoFinder — annotation is an external step, done before MitoCurator.

## `mitfi`

```yaml
mitfi:
  enabled: true               # default
  expected_trna_count: 22     # default
```

Re-annotates tRNAs when the annotator's set is not trustworthy. It fires on a
`tRNA-Stop` call or on a count below `expected_trna_count`, and needs
`tools.mitfi_jar`. 22 is the canonical metazoan number.

The step runs a second pass over intergenic gaps, because a tRNA that loses to
every other hit over the whole molecule can still be called inside an isolated
window: in the stingless bee contig, tRNA-Leu1 scores 12.52 against the
curated molecule's 13.10, does not make the whole-molecule output, and a 211 nt
window around it has MiTFi call it at the same 62 nt as the manual curation. That
was the 22nd tRNA.

## `polish`

```yaml
polish:
  enabled: false              # default
  assembly_fasta: /absolute/path/to/raw_assembly.fasta

  hifi:
    reads: /absolute/path/to/hifi.fastq.gz
    min_mapq: 20              # defaults
    min_baseq: 13
    min_dp: 5
    min_qual: 20
    threads: 8

  illumina:                   # runs after HiFi when both are configured; needs bwa-mem2 or bwa
    r1: /absolute/path/to/illumina_R1.fastq.gz
    r2: /absolute/path/to/illumina_R2.fastq.gz
    min_mapq: 20              # defaults
    min_baseq: 20
    min_dp: 10
    min_qual: 30
    threads: 8
```

Global polish of the **raw** assembly, before annotation. Off by default, and
deliberately so — mind the flow: polish writes a polished FASTA and **stops**.
That FASTA has to be re-annotated (MitoFinder) and `input.mitogenome` pointed at
the new GenBank before `run` can continue from it.

Polishing does not fix CDS. That is the repair step's job, from high-confidence
reads at the locus. Applying a global VCF to a CDS is what this pipeline exists
not to do: on the real stingless bee data it failed on ND1 and CYTB.

The Illumina thresholds are stricter than the HiFi ones (`min_baseq` 20 vs 13,
`min_dp` 10 vs 5, `min_qual` 30 vs 20) because short-read depth is cheap and
short-read mismapping is not.

## `refinement`

```yaml
refinement:
  enabled: true                       # defaults from here down
  annotate_at_rich: true
  at_rich_min_len: 500
  at_rich_min_at: 75.0
  at_rich_repeat_block_size: 55
  at_rich_repeat_min_copies: 3
  at_rich_repeat_min_identity: 0.75
  control_region_flanks: reference
  find_missing_cds_candidates: true
  find_cds_refinement_candidates: true
  find_coord_shift_candidates: true
  coord_shift_min_delta_nt: 9
  orf_min_nt: 150
  cds_refinement_window: 300
```

### rRNA ends over a tRNA

Refinement always pulls back an rRNA end that runs into a neighbouring tRNA to the tRNA
boundary; there is no key to turn it off. A tRNA lying entirely inside the rRNA is left
alone. Each change is listed in `04_refinement/rrna_trimmed.tsv` and noted in the
feature's `inference` qualifier. No base changes.

### `control_region_flanks` — where the control region is looked for

`reference` (the default) reads the pair from `input.reference_gb`: the tRNAs next
to the feature annotated there as the control region (`D-loop`, or a
`misc_feature`/`rep_origin` described as control region or A+T-rich region). The
run prints the pair it took, and the annotation's `inference` qualifier names the
reference. A side whose neighbour is an rRNA, a CDS, or a tRNA that occurs twice
(Leu, Ser) is left open and the other one is the only anchor.

`input.reference_gb` may hold several records. The pair then comes from the last
record that gives one, the rule already used for the genes, so the order of the
records decides; records without a usable control region are passed over. One open
side is enough for a record to count. The accession printed, and written in
`inference`, is that of the record the pair came from.

If no record gives a pair, only the A+T scan runs. The scan
needs `at_rich_min_len` and `at_rich_min_at` (500 bp, 75% A+T), which most
vertebrate control regions do not reach: there, either use a reference that
annotates the region or declare the pair.

A list of `[five_prime_tRNA, three_prime_tRNA]` pairs, tried in order, is used as
given, e.g. `[["tRNA-Pro", "tRNA-Phe"]]` (most fishes and mammals),
`[["tRNA-Glu", "tRNA-Phe"]]` (many birds) or `[["tRNA-Ile", "tRNA-Gln"]]` (many
Hymenoptera). An empty list disables flank detection.

The region is the largest gap between the two tRNAs, with no CDS or rRNA on the
way; other tRNAs may lie there. Without such a gap, it is the largest gap next to
one of them.

In the wrong taxon this **does not fail**. It matches a different gap and reports
`confidence: high` about it. In an anuran run, the Hymenoptera pair found both
tRNAs — they exist in vertebrates too, in the IQM cluster, where tRNA-Ile ends
exactly where tRNA-Gln starts. With no clean gap between them the search fell
back to its single-anchor rule and annotated a **4 bp** control region at 25% A+T,
while the real region was a 6635 bp gap at 74.2%. Always compare
`07_final_molecule/at_rich_region.tsv` against
`06_gene_qc/intergenic_regions.tsv`.

### `find_coord_shift_candidates` and `coord_shift_min_delta_nt`

Sends to the repair step any CDS whose boundary disagrees with the tblastn hit of
the reference protein, even with 0 internal stops and enough length to pass the
completeness checks — the annotator's blind spot. It only fires within the same
locus and the same strand; the repair still decides the sequence from the reads,
not from the reference's length. Turn it off when the reference is too divergent
to serve as a boundary guide.

`coord_shift_min_delta_nt` is the floor, in nt, on the **larger of the two
deviations** (start or end) — not on the length difference, so a whole gene
displaced without changing size still fires.

The tblastn span is the reference protein's length projected onto the molecule,
not a measurement of the gene in this sample. With a congeneric reference the
difference is nearly zero; across families, one or two codons of difference is
ordinary biology. Measured over 11 anuran mitogenomes against references from
other families: of 92 disagreements, **52 were exactly 3 nt and 15 were 6 nt**,
falling to 2 at 9 nt before the real truncations (15 to 300 nt). Hence 9. Lower it
to 3 in taxa with a congeneric reference.

### The A+T-rich region and its tandem repeat

`at_rich_min_len` / `at_rich_min_at` are the A+T scan's thresholds, used when no
flank pair locates the region. `at_rich_repeat_*` look for a tandem repeat inside
the candidate region as supporting evidence: blocks of 55 nt, at least 3 copies,
at least 75% identity between copies. Finding no repeat is recorded, not fatal —
in a real assembly the repeat array is usually collapsed.

### `orf_min_nt` and `cds_refinement_window`

`orf_min_nt` is the shortest ORF the missing-gene scan will propose, in nt. It
has to sit below the shortest real metazoan mitochondrial CDS, which is ATP8:
159 nt in the stingless bee curation, 165 nt in an anuran sample and 168 nt in
the two fish samples. At 150 a real ATP8 is still proposed; much lower and the
candidate table fills with noise.

`cds_refinement_window` is how far around a problematic CDS the refinement looks,
in nt.

## `gene_qc`

```yaml
gene_qc:
  tblastn_evalue: 1.0e-5      # default
```

The e-value for the coordinate QC, where each reference protein is placed back on
the molecule and the annotated boundaries are compared with the hit. This is the
only check that sees a displaced gene with no internal stop. Without
`input.reference_gb` the check does not run.

## `local_consensus`

The repair step. `mode` is the one key to understand before anything else.

```yaml
local_consensus:
  enabled: true               # defaults from here down
  mode: suggest               # diagnose | suggest | apply
  flank_bp: 200
  min_mq: 20
  min_depth: 5
  maj_freq: 0.70
  mafft_max_reads: 500
  mafft_gap_col_threshold: 0.50
  max_n_fraction: 0.05
  completeness_min_ratio: 0.80
  completeness_min_cov: 0.70
  min_identity_pct: 70.0
  min_read_pident: 75.0
  pident_valley_ratio: 0.25
  scaffold_min_identity_pct: 98.0
  tblastn_evalue: 1.0e-5
  shift_nt: 60
  length_tol_frac: 0.15
  max_stops_in_read: 0
  consensus_candidate: "off"   # off | rescue | rescue_detect
  consensus_detect_margin_nt: 30
  threads: 8
```

### `mode`

| | |
|---|---|
| `diagnose` | audit log only; no candidate files |
| `suggest` *(default)* | candidate FASTAs + audit log. **The sequence is untouched.** |
| `apply` | applies the candidates that pass the gates and writes `repaired.gb` |

The intended loop is suggest → review `audit_log.jsonl` → apply, and `apply`
needs to be told what was reviewed (below). Switching the mode and nothing else
stops the run with an error. Any other value of `mode` is an error too. See
[reviewing the audit log](reviewing-the-audit-log.md).

### `apply_genes` and `approved_candidates` — what `apply` may write

```yaml
local_consensus:
  mode: apply
  apply_genes: [ND4, ND2]                     # or: all
  approved_candidates: [c3f2a9c1b44de0a17, c9a0b51e2d7c4f860]
```

`apply` needs both keys.

- `apply_genes` is the list of genes it has permission to write, or `all`. An
  empty list means **none**. Gene names go through the same normalisation as the
  rest of the pipeline, so `COI` and `COX1`, `cob` and `CYTB`, are the same entry.
- `approved_candidates` holds the `candidate_id` of each candidate you reviewed in
  a `suggest` run (column `candidate_id` of `summary.tsv`, and
  `candidate.candidate_id` in the audit log). The id covers the gene, the strand,
  the bases replaced and the bases written. A candidate that the `apply` run
  builds differently — other reads, another reference, another assembly — has
  another id, is logged as `NOT_APPROVED` and is not written.

A gene left out of `apply_genes` is logged as `NOT_SELECTED`. In both cases the
candidate is still built, measured and written to the audit log, with its FASTA on
disk.

You do not have to write the lists by hand: the `report_<organism>.html` of a `suggest` run
has a checkbox per SUGGEST candidate and writes this config for you to copy.

### `approved_two_base_sites` — ambiguity codes and positions with two bases

```yaml
local_consensus:
  approved_two_base_sites: [7160G]            # position in refined.gb, base to write
```

Where the reads split between two bases and the input already has an ambiguity code
that covers both (an `R` where they have G and A), `apply` keeps the code, even
inside an approved candidate: the majority base would drop a variant the reads show.
Listing the site as position and base, plus strand, writes that base instead. The
report has a checkbox for it. Not listed, or the key left out, the code stays, also with
`apply_without_review`. A suspect site and an input with a plain base are not
affected: the candidate is written as it is. See
[positions with two bases](reviewing-the-audit-log.md#two_base_sites-positions-where-the-reads-have-two-bases).

`apply_without_review: true` waives `approved_candidates`, for benchmarks and
other runs where nothing is reviewed. Each applied entry then records
`approval: waived (apply_without_review)` in the audit log.

### Mapping and the read filters

`flank_bp` is the context added around the gene before mapping. `min_mq` is the
mapping-quality floor (`samtools view -q`).

**Illumina reads of a gene located in the assembly are chosen by mapping.** The aligned
part of every read that maps to the region with `min_mq` or better is used, and the
consensus is cut to the gene plus 15 nt on each side. `max_stops_in_read`,
`min_read_pident` and `pident_valley_ratio` do not apply: a 150 nt read covers about
45 aa, so its identity to the reference protein says how conserved that stretch is,
not where the read comes from. Nothing filters nuclear copies here except the mapping
quality and the majority vote. For Illumina, the search that locates the gene is repeated
without the BLAST low-complexity filter (SEG) when it finds nothing: the filter can mask
most of an A+T-rich protein such as ND6. A gene that is still not located goes through the
protein filters below.

In the same case, a run of 21 or more Ns in the region is crossed before the reads are
mapped. The mapped reads and their mates are followed 31 bases at a time from one edge
of the run to the other, by `min_depth` and `maj_freq`, whatever the written length of
the run. The bases found only give the reads something to map to: the candidate is
still their consensus. A run is left as Ns where the reads disagree, run out or
repeat, or with fewer than 31 known bases on either side. A gene missing from the
assembly is not recovered this way.

`max_stops_in_read` is the per-read coding-integrity filter: how many internal
stops a read may carry and still vote. It is sensitive to the technology's error
rate. Measured on a synthetic gene, 0 discards about **68% of the reads at 5%
error (ONT)** and about **2% at 0.2% (HiFi, Illumina)**. For ONT, consider 1.

`min_read_pident` is the identity floor per read, around the divergence expected
within a family. `pident_valley_ratio` is the NUMT filter: nuclear copies of
mitochondrial genes can be far more abundant than the organellar molecule, so
read depth does not identify the mitochondrion. The cutoff is placed at the
valley between the two density peaks rather than at a fixed value, and
`min_read_pident` is the floor it falls back to.

A valley is refused when it would leave too little of the protein covered. That
guard exists because of a real failure: with 150 bp reads an HSP is about 45 aa,
and a 45 aa stretch of a conserved protein matches the reference at 100% by
chance, so the top of the distribution fills with short perfect hits and the scan
mistakes that spike for the mitochondrial population. In COX1 of an amphibian
sample it discarded **1042 of 1079 reads** and left 20.6% of the protein covered.

`mafft_max_reads` caps how many reads reach the alignment. The subsample is
random with a fixed seed — the audit log claims reproducibility — and is not
chosen by where each read falls along the gene. It matters most with short reads,
which are many per gene.

### The consensus

`min_depth` is the minimum number of reads covering a column; below it the column
is dropped. `maj_freq` is the minimum frequency of the majority allele per
column. `mafft_gap_col_threshold` is the gap fraction at which a column is
deleted — this is what fixes frameshifts, and what a coordinate-anchored pileup
cannot see.

Column statistics count a read only where its aligned span covers the column.
Counting gaps over all reads instead makes every column of a short-read alignment
exceed the threshold (a 150 bp read spans ~13% of a 1143 nt gene), which throws
the whole consensus away.

### The acceptance gates

Evaluated in this order; the first that matches decides.

| Parameter | Gate |
|---|---|
| — | the candidate must translate with 0 internal stops |
| `max_n_fraction` | 0.05: ambiguous positions allowed in the candidate |
| `min_identity_pct` | 70.0: protein identity against the reference |
| — | the gene must be locatable in the assembly, or there is nowhere to splice |
| — | the candidate must not be **worse than the annotation it replaces** (`REJECTED_WORSE_THAN_ANNOTATION`) |
| — | in `COORD_SHIFT`, the new CDS must begin with a start codon and end with a stop or a truncated `T`/`TA` (`REJECTED_INVALID_ENDS`) |
| `apply_genes`, `approved_candidates` | in `apply` mode, the gene must be listed (`NOT_SELECTED`) and the candidate reviewed (`NOT_APPROVED`) |

The worse-than-annotation gate is the only one that measures the candidate
against something other than the reference alone, and it has two rulers. The
first compares candidate and annotated CDS **against the same reference
protein**: the candidate's identity may not be lower, and its coverage may not
sit further from 100% — coverage enters as a distance from 100%, because an
annotation that runs past the reference protein's end reaches 101.7% and in the
raw value that would look better than the 100.0% of the candidate correcting
exactly that overrun. The second ruler needs no reference: a candidate that
**shortens** the annotation (fewer sense codons) may not throw away the stop codon
the annotation had;
a truncated stop (`T`/`TA` right before the next RNA, completed by
polyadenylation) counts as one.
Both are recorded on every entry — `annotated_protein_identity_pct`,
`annotated_protein_coverage_pct`, `annotated_terminal_stop`, and the flags
`worse_by_reference` and `drops_terminal_stop` — not only when the gate fires, so
an accepted candidate carries the numbers that say it is better than what it
replaced. A gene with no annotated CDS at all is exempt: there is nothing to
compare against, and that is recovery rather than replacement. An annotated CDS
with an internal stop is **not** exempt, because the stop already costs it
identity, so a true repair beats it anyway.

`completeness_min_ratio` (0.80) and `completeness_min_cov` (0.70) are the
completeness checks against the reference: minimum length ratio and minimum
aligned amino-acid coverage.

`shift_nt` (60) is the boundary search window, ±60 nt at each end, and
`length_tol_frac` (0.15) the length tolerance against the reference inside that
scan. The scan scores candidate windows on start codon, length deviation **and
protein identity**: without identity in the score, windows that tie go to
whichever sits furthest left, which is no criterion at all — in the stingless bee ND3
that duplicated the gene's first four codons and dropped the last four, at the
same length and with no internal stop, so nothing downstream caught it.

`scaffold_min_identity_pct` (98.0) is the expected identity between a candidate
and the stretch of assembly it replaces. A correct scaffold gives 98–100%,
because the candidate differs from the assembly only by the error being repaired.
A median below this across several genes raises `SCAFFOLD_MISMATCH` — diagnostic
only: it means the assembly is not the molecule the reads came from, and no
parameter setting fixes that.

`tblastn_evalue` (1.0e-5) is the e-value for screening reads. Anchoring a gene by
its reference protein uses a looser pair of thresholds internally, not
configurable: e-value 1e-3 with a 15% coverage floor. The e-value scales with
query length, so 1e-5 is too strict for a short protein — in the stingless bee
assembly the true ATP8 locus (52 aa) hits at 3.16e-05 and was being thrown out
with the right coordinates in hand. The coverage floor is what keeps that from
turning into a splice at a locus that does not exist: measured at both extremes,
the gene that anchors with the least coverage is COX1 at 43.1%, the true ATP8
covers 38.5%, and the best hit of ND2 — whose locus is absent from that assembly —
covers 2.8%. 15% sits 5× above the noise and 2.5× below the weakest real gene.

### `consensus_candidate` — a second candidate from the racon consensus

| Value | |
|---|---|
| `off` (default) | the repair is the one above: the candidate comes only from the reads that tblastn finds |
| `rescue` | where the reads leave a problem without a candidate (any outcome but `SUGGEST`, `APPLIED`, `NOT_SELECTED`), a second candidate is tried from the racon consensus of the whole molecule |
| `rescue_detect` | `rescue`, and every annotated CDS whose sequence, ±`consensus_detect_margin_nt` (30), is not in the consensus also becomes a problem, with `problem_reason: CONSENSUS_DIFF` |

The consensus is one round of `racon -u` over the molecule as it arrived, with
the reads mapped by minimap2, computed once per run. It is never written into the
molecule. The stretch of it that matches a gene's region goes through steps [4]–[9]
as ten identical pseudo-reads, so the second candidate meets every gate above, and
`apply_genes`, exactly as a candidate from the reads does. Its entries carry
`candidate_source: racon_consensus`, `primary_action` (what the reads attempt ended
in), `detected_by_consensus`, `consensus_detect_margin_nt` and the racon commands;
`tools` gains `racon`. A gene with no matching stretch ends in
`SKIPPED_NO_RACON_SEGMENT`. The step that moves a CDS start past an upstream stop
reads the BAM, so it does not run for this candidate.

A racon candidate that passes the gates is then compared with the reads, because
the gates measure its protein against the reference and a base racon got wrong can
translate as well as the right one. The reads are mapped to the whole molecule
(once per run, only if needed). At each place where the candidate differs from the
stretch it replaces (differences within 20 nt together, ±30 nt), every read that
spans it counts for the version it is closer to, or for neither on a tie. Unless,
at every such place, at least `min_depth` reads span it and more than half of them are
closer to the candidate, the outcome is `REJECTED_READS_DISAGREE`. A read counts
once, and only if mapped with `min_mapping_quality` or better. The counts are in
`evidence.read_support`. Candidates from the reads path are not checked this way.
The other read counts of a racon candidate (`reads_fetched_from_bam`,
`reads_used_in_mafft` and the like) count copies of the consensus, not reads, and
the report says so.

Needs `racon` on the PATH and exactly one reads file. Measured on HiFi and ONT
only; Illumina and CLR are untested. The consensus is a majority vote, so it
carries no ambiguity codes and lists no two-base sites of its own; the scan of the
whole molecule still covers its positions.

## `final_molecule`

```yaml
final_molecule:
  enabled: true               # defaults
  at_window_size: 500
  at_min_pct: 85.0
  at_min_len: 500
  # expected_length: 19526    # no default; when set, the report compares the final length
```

The last step: final GenBank and FASTA, with explicit circular mitochondrial
annotation and the A+T-rich region. It requires `project.gb_division` and
`project.genetic_code`, and stops with an explicit error when either is missing.

The `at_*` keys here are a second A+T scan, on the final molecule, independent of
the `refinement.at_rich_*` ones: a 500 nt sliding window, at least 85% A+T, at
least 500 nt long.

## `report`

```yaml
report:
  enabled: true               # default
```

`report_<organism>.html` at the top of `output.outdir`, written at the end of `run` — the
page a `suggest` run is reviewed in. The name comes from `project.organism`, with
spaces as underscores (`report_Genus_species.html`); without an organism it is
`report.html`. See [outputs.md](outputs.md#report_organismhtml).
`mitocurator report --config <config>` writes it again for a run directory that
already exists, without re-running anything.

---

## Keys that were removed

Earlier versions of the example config declared the blocks below. Nothing in the
code ever read them, so they have been dropped rather than left to look like
settings:

| Removed | |
|---|---|
| the whole top-level `threads:` block | threads are per step: `local_consensus.threads`, `polish.hifi.threads`, `polish.illumina.threads` |
| the whole `annotation:` block (`run_mitofinder`, `run_arwen`, `run_mitfi`, `run_trnascan`) | annotation is external; the tRNA fallback is controlled by `mitfi.enabled` |
| the whole `qc:` block (`major_overlap_bp`, `low_coverage_threshold`, `flag_internal_stops`, `flag_truncated_genes`) | the QC rules are not configurable |
| the whole `report:` block (`markdown`, `tsv`) | both reports are always written |
| `refinement.expected_gene_set` | the expected gene set is not configured; the CDS part follows `input.reference_gb` |
| `reads.pacbio_clr` | the key is `reads.clr` — a path under `pacbio_clr` was silently ignored |
| `reads.illumina_se` | single-end reads are not read; use `illumina_r1` |

An old config carrying them still works: unknown keys are merged in and ignored.
