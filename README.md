<p align="center">
  <img src="docs/img/mitocurator-logo.png" alt="MitoCurator" width="700">
</p>

<p align="center">
  <b>Evidence-driven curation of metazoan mitogenomes.</b><br>
  It does not just annotate — it repairs the sequence from read evidence,<br>
  and logs every decision.
</p>

<p align="center">
  Status: active development (<code>v0.1-dev</code>) · Python 3.11 · not yet released
</p>

---

## What it is

MitoCurator is a curation pipeline for metazoan mitochondrial genomes assembled from
long reads, short reads or hybrid data.

Annotators such as MITOS2, MitoFinder and MitoZ answer *where the genes are*. They
take the assembled sequence as given. When the assembly itself carries an indel, a
collapsed repeat or a misplaced boundary, the annotation inherits the error —
typically surfacing as a CDS that translates with internal stop codons, or as an
expected gene that is simply missing.

MitoCurator starts where the annotator stops:

- it **diagnoses** the mitogenome gene by gene (internal stops, truncation, boundary
  disagreement, missing genes, overlaps, intergenic regions);
- it **repairs** the sequence from direct read evidence — never from a global VCF;
- it **records every repair decision** in an append-only JSONL audit log, with the
  evidence, the proposed candidate, the action taken, the exact commands and the tool
  versions.

The repair writes no base without evidence, and by default none without your explicit
approval. The annotation edits made before the repair (see
[below](#before-the-repair)) do not wait for approval.

The pipeline grew out of the manual curation of stingless bee, fish and amphibian
mitogenomes — long and short reads, vertebrate and invertebrate genetic codes.

## How it works

<p align="center">
  <img src="docs/img/figure1-pipeline.png" width="100%"
       alt="MitoCurator pipeline in five stages: input (assembly, reads and reference), preparation (optional polishing, external annotation, tRNA fallback, origin placement), diagnosis (internal stops, missing genes, truncation, displaced boundaries, ambiguous bases), local consensus repair (reads at the locus, identity and coding-integrity screens, MAFFT, per-column majority consensus, acceptance gates that accept or refuse the candidate, checks of every CDS end, optional racon candidate) and QC and export. Polishing and repair write audit_log.jsonl, the other steps write their own reports, and the operating mode of the repair — diagnose, suggest or apply — decides whether an accepted candidate is written to the molecule.">
</p>

<p align="center">
  <sub><b>Figure 1</b> — from assembled genome to curated molecule. Section marks refer to the manuscript.</sub>
</p>

### Before the repair

These steps run in every mode. They do not wait for approval, and each leaves its own
file in the run directory.

- **Origin.** A circular molecule is rotated to `project.rotate_to` before anything
  reads it as a linear string.
- **tRNAs.** When the annotator's tRNA set is unreliable, its invalid and duplicated
  calls are removed and MiTFi adds the missing ones (needs `tools.mitfi_jar`).
- **rRNA ends.** An rRNA end that runs into a neighbouring tRNA is pulled back to the
  tRNA boundary (`04_refinement/rrna_trimmed.tsv`).
- **Control region.** It is annotated between the tRNAs that flank it in the reference,
  or by an A+T scan (`04_refinement/added_features.tsv`).

No base changes in these steps. Global polishing, which does change bases, is off by
default and is a separate step.

### The repair, in one paragraph

For each problematic CDS: the reference protein is placed on the molecule with
`tblastn`; reads covering that region are extracted from the BAM; each read is screened
by `tblastn` identity and by coding integrity (internal stops per read); the surviving
reads are aligned with MAFFT; a per-column majority consensus is derived (columns below
`min_depth` or below `maj_freq` are discarded; columns where most reads carry a gap
remove a base — this is what fixes frameshifts, which a coordinate-anchored pileup
cannot see); the candidate is then re-translated and must come out clean before it can
be accepted.

### A second candidate from a racon consensus (optional, off by default)

`local_consensus.consensus_candidate` adds a [racon](https://github.com/isovic/racon)
consensus of the whole molecule as a second source of candidates: `rescue` tries it
where the reads above leave a problem with nothing to apply, and `rescue_detect` also
flags every annotated CDS that differs from that consensus. The consensus is never
written into the molecule: its candidate meets the same gates, and is refused unless
more than half of the reads at every changed site carry it. See
[`docs/configuration.md`](docs/configuration.md).

### Checks around the repair

- **Linear molecules** (`project.topology: linear`) are not rotated, and their two ends
  are not treated as a junction.
- **Origin inside a gene.** On a circular molecule, when the annotation of `rotate_to`
  is cut short and the origin splits the gene, the origin is moved off it before the
  repair. No base changes.
- **Ambiguous bases.** A CDS with any base outside ACGT goes to the repair; positions
  where the reads split between two bases are listed, over the whole molecule, in the
  audit log and in the report.
- **Stop codons.** After the repairs, the 3' end of every CDS is checked against the
  reads for a lost stop base, and a `T`/`TA` stop left out of the annotation is added.
  Both follow the operating mode, as a repair does.
- **Early start.** When every internal stop of a CDS lies before the point where the
  reference protein begins, the start is moved past the last one, if the reads agree
  with the assembly there. Only the annotation changes, and it follows the mode too.
- **CDS boundaries.** The QC step flags a missing stop codon, a first codon that is not
  a start codon, and a CDS read on into the next RNA. These flags only report.

## Three modes — nothing is applied by surprise

`local_consensus.mode` in `config.yaml` governs the repair step:

| Mode | What it does |
|---|---|
| `diagnose` | Writes the audit log only. No candidate files. |
| `suggest` *(default)* | Writes candidate FASTAs + audit log. **The GenBank sequence is untouched.** |
| `apply` | Applies accepted candidates and writes `repaired.gb`, which feeds the downstream steps. |

`apply` writes only what you reviewed: `local_consensus.apply_genes` (a list of genes, or
`all`) and `local_consensus.approved_candidates`, the ids of the candidates you accepted.
The `report_<organism>.html` of a `suggest` run writes both into an apply config. Anything else is
still built and logged, as `NOT_SELECTED` or `NOT_APPROVED`.

The intended loop is **suggest → review the audit log → apply**:

```bash
# 1. propose — nothing is modified
python -m mitocurator.cli run --config config.yaml      # local_consensus.mode: suggest

# review:
#   report_<organism>.html                     the candidates and their evidence on one page
#   05_local_consensus/audit_log.jsonl         one decision per gene, with evidence
#   05_local_consensus/summary.tsv             tabular overview
#   05_local_consensus/<GENE>/*_candidate.fa   the proposed sequences

# 2. apply what you accepted, with the config copied from report_<organism>.html
python -m mitocurator.cli run --config config_apply.yaml
```

## What it refuses to do

A repair is only as good as the evidence behind it, so a candidate has to survive a set
of gates before it can be applied. Every rejection is written to the audit log with the
numbers that caused it:

| Audit action | Meaning |
|---|---|
| `REJECTED_STOPS_REMAIN` | The candidate still translates with internal stop codons. |
| `REJECTED_WORSE_THAN_ANNOTATION` | Measured against the same reference protein, the candidate's identity is lower than that of the CDS it would replace, or its coverage further from 100% — or it shortens the annotation and discards the stop codon the annotation had. |
| `REJECTED_INVALID_ENDS` | `COORD_SHIFT` only: the new boundaries would leave the CDS without a start codon of the genetic code, or without a stop codon or truncated `T`/`TA` stop. The annotation is kept. |
| `REJECTED_LOW_IDENTITY` | Protein identity against the reference below `min_identity_pct`. |
| `REJECTED_HIGH_N` | Ambiguous positions above `max_n_fraction`. |
| `REJECTED_NO_BOUNDARY_FIT` | No start/stop boundary fits within the search window. |
| `REJECTED_NO_READ_EVIDENCE` | No read evidence supports the change. |
| `REJECTED_NO_ANCHOR_IN_ASSEMBLY` | The candidate cannot be anchored back onto the assembly. |
| `REJECTED_ANCHOR_ON_OTHER_GENE` | The anchor lies on another gene's CDS — a paralog, usually because the gene is absent from the assembly. |
| `REJECTED_CROSSES_ORIGIN` | The gene runs past the end of the linear sequence and no shorter window fits inside it. |
| `REJECTED_READS_DISAGREE` | Racon candidates only: at some changed site, no more than half of the reads carry the new sequence. |
| `SKIPPED_NO_REFERENCE` | No reference protein for this gene — nothing to compare against. |
| `TERMINAL_STOP_READS` (problem) | The reads restore a base lost from a gene's stop codon; checked at the 3' end of every CDS. `SKIPPED_ACROSS_ORIGIN` when that edit would straddle the record's origin. |
| `TRUNCATED_STOP_UNANNOTATED` (problem) | A CDS without a stop codon, with only `T` or `TA` before the next RNA, takes those bases as its truncated stop. Annotation only: no base changes. |
| `SCAFFOLD_MISMATCH` | Diagnostic only: the candidate and the assembly region it would replace are too divergent, across several genes — a sign that the assembly is not the molecule the reads came from. |

Two further safeguards worth knowing about:

- **NUMT filter.** Nuclear copies of mitochondrial genes can be far more abundant than
  the organellar molecule itself, so read depth alone does not identify the
  mitochondrion. Reads are screened by `tblastn` identity, and the cutoff is placed at
  the valley between the two density peaks (`pident_valley_ratio`) rather than at a
  fixed value, with `min_read_pident` as a floor.
- **Length budget.** A gene whose repair inserts more sequence than the excised span is
  probably duplicating coding sequence. This is flagged, loudly, and recorded — not
  silently rejected.

## The audit log

One JSON object per decision, appended to `05_local_consensus/audit_log.jsonl`:

<p align="center">
  <img src="docs/img/audit-log-entry.png" width="100%"
       alt="Excerpt of one audit-log entry, the repair of ND5, with its fields grouped by colour: what was found (problem), evidence from the reads (read counts, stop codons before and after, thresholds, two-base sites), gate measurements (identities, length budget, overlap with other genes, splice coordinates), candidate (id, sequence, length, stops, FASTA path), decision (action) and provenance (tool versions, command lines, MitoCurator version).">
</p>

<p align="center">
  <sub><b>Figure 2</b> — Excerpt of the entry for ND5 of <i>Gaidropsarus vulgaris</i>, repaired from HiFi reads. The error, one inserted base, was introduced on purpose for the benchmark. Ellipses mark omitted fields and shortened values.</sub>
</p>

Every claim about the curated mitogenome can be traced back to the reads that produced
it, with the command line that produced them.

Reading one of these entries and deciding whether to accept the candidate is the actual
curation work, and it has its own page:
[**reviewing the audit log**](docs/reviewing-the-audit-log.md) — what each field means,
which six questions decide a candidate, four worked examples from real runs, and what
changes when you switch to `apply`.

## Installation

```bash
git clone https://github.com/thiagomaframg/mitocurator.git
cd mitocurator
mamba env create -f environment.yml
conda activate mitocurator
pip install .
mitocurator --help
```

External tools expected on `PATH` or declared in `config.yaml`: `minimap2`, `samtools`,
`bcftools`, `blastn`, `tblastn`, `blastp`, `mafft`, `seqkit`, plus `racon` when
`local_consensus.consensus_candidate` is on. MitoCurator does not run an annotator:
annotate the assembly first (e.g. with MitoFinder, MITOS2 or MitoZ) and give the GenBank
as `input.mitogenome`.

## Quick start

Three ready-made configurations live in [`examples/`](examples/): `minimal.yaml`,
`invertebrate_hifi.yaml` and `vertebrate_illumina.yaml`. Start from whichever
matches your data:

```bash
cp examples/minimal.yaml config.yaml
```

Edit `config.yaml` — **always use absolute paths** — then:

```bash
python -m mitocurator.cli check-tools --config config.yaml
```

```bash
python -m mitocurator.cli run --config config.yaml
```

### Commands

| Command | What it does |
|---|---|
| `check-tools` | Verifies every external tool declared in `config.yaml`. |
| `run` | The full workflow described above. |
| `diagnose` | Gene-level QC report only. |
| `rotate` | Rotates a circular, annotated GenBank to start at a chosen gene. |
| `polish` | Global polish of a raw assembly FASTA with HiFi and/or Illumina reads. |
| `final-molecule` | Final GenBank/FASTA plus A+T-rich region annotation. |
| `fetch-reference` | Downloads the closest species' complete mitogenome from NCBI (`--taxon`, `--out`). Takes no `--config`. |
| `report` | Writes `report_<organism>.html` for an existing run directory. |

Every command except `fetch-reference` takes `--config config.yaml`.

### Configuration you should not leave at the default

```yaml
project:
  genetic_code: 5     # 5 = invertebrate mito, 2 = vertebrate mito
  gb_division: INV    # required by the final step: INV, VRT, PLN, MAM… — it goes on the LOCUS line
  rotate_to: COX1     # any gene in the annotation; names are normalised (COI = COX1, cob = CYTB)

reads:
  technology: hifi           # hifi | ont | clr | illumina → minimap2 preset

# refinement:
  # tRNAs flanking the control region. Read by default from the control region
  # annotated in input.reference_gb; declare them if the reference has none.
  # control_region_flanks: [["tRNA-Pro", "tRNA-Phe"]]

local_consensus:
  max_stops_in_read: 0       # consider 1 for ONT: at 5% error, 0 discards ~68% of the reads
  min_depth: 5
```

Every parameter you do not declare comes from the versioned defaults in
[`mitocurator/assets/default_params.yaml`](mitocurator/assets/default_params.yaml), which
your config is merged on top of, key by key.
[`docs/configuration.md`](docs/configuration.md) documents all of them, including the
measurement behind each chosen default, and
[`examples/README.md`](examples/README.md) lists the handful of keys you actually have to
decide on, and why each one has no safe default.

## Output layout

```
report_<organism>.html  review page: candidates, their evidence, and an apply config
00_logs/              tool check
01_polish/            global polish (optional)
02_rotation/          rotated molecule (circular molecules)
03_mitfi_fallback/    tRNA re-annotation when the annotator's tRNA set is unreliable
04_refinement/        refined.gb, expected gene set, missing/boundary candidates, trimmed rRNAs
05_local_consensus/   audit_log.jsonl, summary.tsv, per-gene candidates, repaired.gb
06_gene_qc/           gene_qc.tsv, problematic_features.tsv, diagnostic_summary.md
07_final_molecule/    final_molecule.gb, final_molecule_report.md
```

[`docs/outputs.md`](docs/outputs.md) goes file by file: what every TSV column means, and
the three things to know before reading any of them.

The numeric prefixes follow the order in which the folders are first written. A step that
is off or does not apply writes no folder, so a run can skip numbers. A circular molecule
is rotated twice: before the tRNA and refinement steps (`02_rotation/before_refinement/`)
and again after local consensus (`02_rotation/`). The names of the polish, local
consensus and final molecule folders are configurable under `output.step_dirs`.

In `mode: suggest` no `repaired.gb` is written, so rotation and the final diagnosis run
on the uncorrected `refined.gb`. This is intentional: the report then reflects the
pre-repair state, which is what you want while reviewing candidates.

## External tools

- **MitoFinder** is not called by `run`. It may require Python 2.7, so `check-tools`
  can verify an installation in three modes (`python_interpreter`, `conda_env`,
  `wrapper`):

  ```yaml
  tools:
    mitofinder:
      enabled: true
      mode: python_interpreter
      python2: /usr/bin/python2.7
      script: /full/path/to/MitoFinder/mitofinder
  ```

- **tRNA annotation**: MiTFi is preferred. ARWEN is optional and tends to over-predict
  tRNAs; the MiTFi fallback is triggered by a `tRNA-Stop` call or by a tRNA count below
  `mitfi.expected_trna_count`. MiTFi is a jar, and there is no default path for it —
  set `tools.mitfi_jar` or the step is skipped with a warning.
- **minimap2 presets** follow the read technology: HiFi `-x map-hifi`, ONT `-x map-ont`,
  PacBio CLR `-x map-pb`, Illumina `-ax sr`.

## Scope and limitations

- Metazoan mitochondrial genomes. The genetic code always comes from
  `project.genetic_code`; nothing taxon-specific is hardcoded.
- A reference mitogenome (`input.reference_gb`) is required for most of the repair
  logic: without a reference protein for a gene, that gene is skipped and logged.
  `mitocurator fetch-reference --taxon "<species or TaxID>" --out ref.gb` downloads
  the complete mitogenome of the closest species in NCBI whose 13 CDS pass.
- Annotation is not performed by MitoCurator: it starts from an annotated GenBank.
- **Validation status.** The repair has been tested by injecting errors into PacBio HiFi
  and ONT datasets (scripts in [`benchmark/`](benchmark/)). **Illumina is experimental:**
  it was tested the same way on three species with HiFi and Illumina reads of the same
  individual or line (*Bombus terrestris*, *Drosophila simulans*, *Heterocephalus glaber*)
  and restored as many CDS as HiFi (0.0 to +5.8 percentage points). It missed one of the
  three criteria set beforehand: in *H. glaber*, 119 of the 130 CDS repaired match the
  deposited sequence (91.5%, for a minimum of 95%). All 11 differences are one CYTB
  position where most reads disagree with that sequence, and HiFi differs there too. The
  same species were used to develop the method. Check every candidate against the assembly
  and the reads. PacBio CLR is untested. The racon candidate did not meet
  the acceptance criteria of a test on species not used to design it
  ([`benchmark/e6_case.sh`](benchmark/e6_case.sh)), so it stays off by default.
- Polishing the raw assembly is a separate step: with `polish.enabled`, `run` stops after
  it, since the polished FASTA has to be re-annotated first.
- Reads of one technology per run.
- Pre-release software under active development. Interfaces and defaults may change.

## Tests

With the tools of `environment.yml` on the `PATH`:

```bash
python tests/run_all.py
```

## Origin and citation

MitoCurator was built from the manual curation of stingless bee, fish and amphibian
mitogenomes, and that curation work is the project's regression test.

### Citation

The manuscript describing the pipeline is **in preparation**:

> Mafra Batista T, Oliveira Hilário H, Nunes R, Cardoso de Carvalho D, Franco GR.
> *MitoCurator: an evidence-driven pipeline for reproducible curation of metazoan
> mitochondrial genomes.* Manuscript in preparation.

Until it is published, please cite this repository for the version you ran —
GitHub's "Cite this repository" button reads [`CITATION.cff`](CITATION.cff) and
gives you APA or BibTeX. The journal, year and DOI will be added there once the
article is out.

## License

MIT — see [`LICENSE`](LICENSE).
