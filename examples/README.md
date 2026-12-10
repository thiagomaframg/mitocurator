# Example configurations

Three starting points. Copy one, replace the paths, run.

| File | Scenario |
|---|---|
| [`minimal.yaml`](minimal.yaml) | The smallest config that runs. Everything else falls back to a default. |
| [`invertebrate_hifi.yaml`](invertebrate_hifi.yaml) | Invertebrate mitogenome (genetic code 5, division `INV`) from PacBio HiFi reads — the case the pipeline was built on. |
| [`vertebrate_illumina.yaml`](vertebrate_illumina.yaml) | Vertebrate mitogenome (genetic code 2, division `VRT`) from paired-end Illumina reads. |

None of them runs as shipped: the input paths are placeholders, because the
example data would have to be a mitogenome, a reference and a read set of its
own. What they do give you is every key you actually have to decide on, with the
right value for the scenario already in place.

## Running one

```bash
cp examples/minimal.yaml config.yaml
```

Edit `config.yaml` — **absolute paths only**, the pipeline creates
subdirectories and calls external tools from other working directories — then:

```bash
python -m mitocurator.cli check-tools --config config.yaml
```

```bash
python -m mitocurator.cli run --config config.yaml
```

`config.yaml` at the root is in `.gitignore`, so your own paths stay out of git.

## What you have to change

Five lines, in every one of the three files:

- `input.mitogenome` — the annotated assembly, as GenBank. MitoCurator does not
  annotate: run MitoFinder, MITOS2 or MitoZ first and point this at the result.
- `input.reference_gb` — an annotated reference mitogenome. The reference
  proteins are what locates each gene and what every candidate is measured
  against; without one for a given gene, that gene is skipped and logged.
- `output.outdir` — where the run writes.
- the read file(s) under `reads` — the key has to match `reads.technology`:
  `hifi`, `ont`, `clr`, or `illumina_r1` + `illumina_r2`.
- `project.organism` — it goes on the SOURCE line of the final GenBank.

And four values that are not paths but are not safe defaults either:

- `project.genetic_code` — 5 for invertebrate mitochondrial, 2 for vertebrate.
  Nothing in the pipeline is taxon-specific; this key is where the taxon enters.
- `project.gb_division` — `INV`, `VRT`, `MAM`, `PLN`… The final step stops
  without it.
- `project.rotate_to` — the gene the circular molecule starts at. Gene names are
  normalised, so `COI` and `COX1` are the same thing, as are `cob` and `CYTB`.
- `refinement.control_region_flanks` — the tRNA pair flanking the control
  region, 5' → 3'. By default it is read from the control region annotated in
  `input.reference_gb`. Declare it when the reference annotates none (many birds:
  `tRNA-Glu`, `tRNA-Phe`; most fishes and mammals: `tRNA-Pro`, `tRNA-Phe`).

## Everything else

The examples leave most parameters out, and a parameter left out takes its
default. The defaults are versioned inside the package, in
[`mitocurator/assets/default_params.yaml`](../mitocurator/assets/default_params.yaml),
and your config is merged on top of them key by key. All of them are documented,
with the measurement behind each one, in
[`docs/configuration.md`](../docs/configuration.md).

Two defaults worth knowing before the first run:

- `local_consensus.mode` is `suggest`: candidates and the audit log are written,
  **the sequence is not touched**. The intended loop is suggest → review
  `audit_log.jsonl` → set `mode: apply`.
- `tools.mitfi_jar` has no default, because MiTFi is a jar with no canonical
  location. Without that key the tRNA re-annotation step is skipped with a
  warning and the rest of the run continues.
