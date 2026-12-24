from __future__ import annotations
import argparse
import json
from pathlib import Path
import pandas as pd
from .utils import load_config, ensure_dir, safe_get
from .check_tools import check_tools
from .gene_qc import diagnose
from .rotate import move_origin_off_split_genes, rotate_to_gene
from .refinement import refine_annotation
from .local_consensus import (_resolve_reads, apply_approval,
                              repair_cds_local_consensus)
from .io import read_record, write_record
from .final_molecule_preparation import run_final_molecule_preparation
from .polish import run_global_polish
from .mitfi import apply_mitfi_fallback
from .report import write_report
from .fetch_reference import fetch_reference


def outdir_from_config(config: dict) -> Path:
    outdir = safe_get(config, ["output", "outdir"], None)
    if not outdir:
        project = safe_get(config, ["project", "name"], "mitocurator_run")
        outdir = str(Path.cwd() / project)
    return ensure_dir(outdir)


def _load_problems(ref_dir: Path) -> list[dict]:
    """Build problems list from refinement TSVs for repair_cds_local_consensus.

    Sources (never overlap — cds_tsv covers annotated genes, miss_tsv covers absent genes):
    - cds_refinement_candidates.tsv: all rows (INTERNAL_STOP, INCOMPLETE_LENGTH,
      INCOMPLETE_COVERAGE, COORD_SHIFT). Column aliases old_start/old_end/old_strand/
      old_internal_stop_count are resolved inside repair_cds_local_consensus.
    - missing_gene_candidates.tsv: top-1 candidate per gene (TSV is already
      sorted by internal_stop_count ASC, length_nt DESC).
    """
    problems: list[dict] = []

    cds_tsv = ref_dir / "cds_refinement_candidates.tsv"
    if cds_tsv.exists():
        df = pd.read_csv(cds_tsv, sep="\t")
        if not df.empty:
            problems.extend(df.to_dict("records"))

    miss_tsv = ref_dir / "missing_gene_candidates.tsv"
    if miss_tsv.exists():
        df = pd.read_csv(miss_tsv, sep="\t")
        if not df.empty:
            problems.extend(df.drop_duplicates(subset="gene", keep="first").to_dict("records"))

    return problems


def cmd_check_tools(args):
    config = load_config(args.config)
    outdir = ensure_dir(outdir_from_config(config) / "00_logs")
    outfile = check_tools(config, outdir)
    print(f"Tool check written to: {outfile}")


def cmd_diagnose(args):
    config = load_config(args.config)
    outdir = ensure_dir(outdir_from_config(config) / "06_gene_qc")
    diagnose(config, outdir)
    print(f"Diagnostic files written to: {outdir}")


def cmd_rotate(args):
    config = load_config(args.config)
    outdir = ensure_dir(outdir_from_config(config) / "02_rotation")
    out = rotate_to_gene(config, outdir)
    print(f"Rotated GenBank written to: {out}")


def cmd_polish(args):
    config = load_config(args.config)
    value = args.input or safe_get(config, ["polish", "assembly_fasta"], None)
    assembly = Path(value) if value else None
    if assembly is None or not assembly.is_file():
        raise SystemExit(
            "Assembly FASTA not found. Provide --input or set polish.assembly_fasta in config."
        )
    root = outdir_from_config(config)
    out = run_global_polish(config, assembly, root)
    print(f"Polished FASTA written to: {out}")


def _final_molecule(config: dict, input_gb: Path, outdir: Path) -> Path:
    """run and final-molecule read the final_molecule block the same way."""
    fm_cfg = safe_get(config, ["final_molecule"], {}) or {}
    return run_final_molecule_preparation(
        config,
        input_gb,
        outdir,
        at_window_size=int(fm_cfg.get("at_window_size", 500)),
        at_min_pct=float(fm_cfg.get("at_min_pct", 85.0)),
        at_min_len=int(fm_cfg.get("at_min_len", 500)),
        expected_length=fm_cfg.get("expected_length"),
    )


def cmd_final_molecule(args):
    config = load_config(args.config)
    input_gb = Path(config["input"]["mitogenome"])
    step_name = safe_get(config, ["output", "step_dirs", "final_molecule"], "07_final_molecule")
    outdir = ensure_dir(outdir_from_config(config) / step_name)
    out = _final_molecule(config, input_gb, outdir)
    print(f"Final molecule written to: {out}")


def cmd_run(args):
    config = load_config(args.config)
    # Refuse an unusable mode or apply approval before any step runs.
    if safe_get(config, ["local_consensus", "enabled"], True):
        apply_approval(config, safe_get(config, ["local_consensus", "mode"], "suggest"))
        _resolve_reads(safe_get(config, ["reads"], {}))
    root = outdir_from_config(config)
    print(f"MitoCurator run directory: {root}")

    logs = ensure_dir(root / "00_logs")
    tc = check_tools(config, logs)
    print(f"[1/9] Tool check: {tc}")

    # [2/9] Global polish — optional; runs on the raw assembly FASTA before
    # annotation. The polished sequence has no annotation, so the run stops there:
    # going on would curate the old GenBank, without the polishing.
    if bool(safe_get(config, ["polish", "enabled"], False)):
        assembly_fasta_path = safe_get(config, ["polish", "assembly_fasta"], None)
        if assembly_fasta_path:
            if not Path(assembly_fasta_path).is_file():
                raise SystemExit(f"polish.assembly_fasta: no such file: {assembly_fasta_path}")
            polished = run_global_polish(config, Path(assembly_fasta_path), root)
            print(f"[2/9] Polish: {polished}")
            print("      The run stops here. Annotate the polished FASTA with MitoFinder, "
                  "set input.mitogenome to the resulting GenBank and polish.enabled to "
                  "false, and run again.")
            return
        print("[2/9] Polish: skipped (polish.assembly_fasta not set)")
    else:
        print("[2/9] Polish: disabled")

    annotated_gb = config["input"]["mitogenome"]
    original_gb = annotated_gb   # the annotator's file, beside its ARWEN output
    print(f"[3/9] MitoFinder annotation: {annotated_gb}")

    # A circular molecule is rotated to project.rotate_to BEFORE any step that reads
    # it as a linear string. The annotator's origin is arbitrary, and a gene that
    # crosses it reaches refinement truncated and local consensus split in two:
    # B. terrestris OU342939.1 starts inside ND4L, MitoFinder annotated 171 of its
    # ~267 nt, the tblastn anchor stopped at position 0, and the apply of a run with
    # no error to repair inserted a 264 nt candidate over 168 nt — duplicating the
    # 96 nt already present at the other end of the molecule. Step [7] still
    # rotates after the repairs, which may move the start of the target gene.
    if str(safe_get(config, ["project", "topology"], "circular")) == "circular":
        try:
            early_dir = ensure_dir(root / "02_rotation" / "before_refinement")
            annotated_gb = str(rotate_to_gene(config, early_dir))
            config["input"]["mitogenome"] = annotated_gb
            print(f"      Rotated before refinement: {annotated_gb}")
        except Exception as e:
            print(f"      Rotation before refinement skipped/failed: {e}")
        # The annotation may be what is wrong: see move_origin_off_split_genes.
        annotated_gb = str(move_origin_off_split_genes(
            config, Path(annotated_gb),
            ensure_dir(root / "02_rotation" / "before_refinement")))
        config["input"]["mitogenome"] = annotated_gb

    # [4/9] MiTFi tRNA fallback — triggered when ARWEN produces tRNA-Stop or total
    # tRNA count is below the expected number configured in mitfi.expected_trna_count.
    mitfi_enabled = bool(safe_get(config, ["mitfi", "enabled"], True))
    mitfi_gb = annotated_gb
    mitfi_jar_cfg = safe_get(config, ["tools", "mitfi_jar"], None)
    mitfi_jar = Path(mitfi_jar_cfg) if mitfi_jar_cfg else None
    if mitfi_enabled:
        if mitfi_jar is None:
            print("[4/9] MiTFi tRNA fallback: skipped "
                  "(set tools.mitfi_jar in config.yaml to enable it)")
        elif not mitfi_jar.exists():
            print(f"[4/9] MiTFi tRNA fallback: skipped (jar not found: {mitfi_jar})")
        else:
            expected_trna = int(safe_get(config, ["mitfi", "expected_trna_count"], 22))
            genetic_code = int(safe_get(config, ["project", "genetic_code"], 5))
            mitfi_dir = ensure_dir(root / "03_mitfi_fallback")
            record_mitfi, fmt_mitfi = read_record(annotated_gb)
            audit_mitfi = apply_mitfi_fallback(
                record_mitfi, mitfi_jar, genetic_code, mitfi_dir, expected_trna,
                source_gb=original_gb,
            )
            with open(mitfi_dir / "audit.json", "w", encoding="utf-8") as fh:
                json.dump(audit_mitfi, fh, indent=2)
            if audit_mitfi["mitfi_triggered"]:
                mitfi_gb = mitfi_dir / "annotated_patched.gb"
                write_record(record_mitfi, mitfi_gb, fmt_mitfi)
                print(
                    f"[4/9] MiTFi tRNA fallback: triggered — "
                    f"{audit_mitfi['trnas_before']} → {audit_mitfi['trnas_after']} tRNAs; "
                    f"reason: {audit_mitfi['trigger_reason']}"
                )
            else:
                print(
                    f"[4/9] MiTFi tRNA fallback: not triggered "
                    f"({audit_mitfi['trnas_before']} tRNAs, no tRNA-Stop)"
                )
    else:
        print("[4/9] MiTFi tRNA fallback: disabled")

    refinement_enabled = bool(safe_get(config, ["refinement", "enabled"], True))
    refined_gb = mitfi_gb
    ref_dir = None
    if refinement_enabled:
        ref_dir = ensure_dir(root / "04_refinement")
        refined_gb = refine_annotation(config, mitfi_gb, ref_dir)
        print(f"[5/9] Annotation refinement: {refined_gb}")
    else:
        print("[5/9] Annotation refinement: disabled")

    # [6/9] Local consensus repair (suggest → review audit_log → re-run with apply).
    # mode=suggest: only candidate FASTAs and audit_log written; record unchanged.
    # mode=apply:   record modified in-place; repaired.gb written and passed downstream.
    lc_enabled = bool(safe_get(config, ["local_consensus", "enabled"], True))
    lc_mode = safe_get(config, ["local_consensus", "mode"], "suggest")
    lc_gb = refined_gb
    lc_dir = None
    lc_entries = []
    if lc_enabled:
        if ref_dir is None:
            print("[6/9] Local consensus: skipped (refinement disabled — TSVs unavailable)")
        else:
            problems = _load_problems(ref_dir)
            # With no problem flagged the step still runs: the 3' end of every CDS is
            # checked against the reads (_terminal_stop_check), and a lost stop base
            # is exactly what the refinement does not see.
            if not problems:
                print("[6/9] Local consensus: no problems in refinement TSVs; "
                      "checking CDS ends against the reads")
            step_name = safe_get(config, ["output", "step_dirs", "local_consensus"],
                                 "05_local_consensus")
            lc_dir = ensure_dir(root / step_name)
            record, fmt = read_record(refined_gb)
            lc_entries = repair_cds_local_consensus(
                config, record, problems, root, mode=lc_mode
            )
            if lc_mode == "apply":
                lc_gb = lc_dir / "repaired.gb"
                write_record(record, lc_gb, fmt)
            print(f"[6/9] Local consensus ({lc_mode}): {lc_dir}")
            # A gene that inserts more than the splice removes is duplicating
            # coding sequence. It is a flag, not a refusal — see
            # LENGTH_BUDGET_MAX_RATIO; the audit log has the evidence.
            over = [
                e for e in (lc_entries or [])
                if (e.get("evidence") or {}).get("length_budget_exceeded")
            ]
            if over:
                print(f"[6/9] WARNING: {len(over)} gene(s) insert more than the "
                      f"splice removes — possible duplication:")
                for e in over:
                    ev = e["evidence"]
                    print(f"         {e['gene']}: inserts {ev['inserted_length_nt']} nt "
                          f"over a span of {ev['excised_span_nt']} nt "
                          f"(ratio {ev['length_budget_ratio']})")
    else:
        print("[6/9] Local consensus: disabled")

    config["input"]["mitogenome"] = str(lc_gb)
    topology = str(safe_get(config, ["project", "topology"], "circular"))
    if topology != "circular":
        # Rotating a linear molecule joins its two ends into a false junction.
        print(f"[7/9] Rotation: skipped (project.topology = {topology})")
    else:
        try:
            rot_dir = ensure_dir(root / "02_rotation")
            rotated_input = rotate_to_gene(config, rot_dir)
            print(f"[7/9] Rotation: {rotated_input}")
            config["input"]["mitogenome"] = str(rotated_input)
        except Exception as e:
            print(f"[7/9] Rotation skipped/failed: {e}")
            print("      Proceeding with current annotation for diagnosis.")

    qc_dir = ensure_dir(root / "06_gene_qc")
    diagnose(config, qc_dir)
    print(f"[8/9] Diagnosis: {qc_dir}")

    fm_dir = None
    fm_enabled = bool(safe_get(config, ["final_molecule", "enabled"], True))
    if fm_enabled:
        fm_step = safe_get(config, ["output", "step_dirs", "final_molecule"], "07_final_molecule")
        fm_dir = ensure_dir(root / fm_step)
        fm_input = Path(config["input"]["mitogenome"])
        fm_out = _final_molecule(config, fm_input, fm_dir)
        print(f"[9/9] Final molecule: {fm_out}")
    else:
        print("[9/9] Final molecule preparation: disabled")

    report = None
    if bool(safe_get(config, ["report", "enabled"], True)) and ref_dir is not None:
        report = write_report(config, Path(args.config), root, lc_entries or [])
        print(f"Report: {report}")

    print("\nMain outputs:")
    print(f"  {logs / 'tool_check.tsv'}")
    if mitfi_enabled and mitfi_jar is not None and mitfi_jar.exists():
        mitfi_out_dir = root / "03_mitfi_fallback"
        print(f"  {mitfi_out_dir / 'audit.json'}")
    print(f"  {root / '04_refinement' / 'refined.gb'}")
    print(f"  {root / '04_refinement' / 'expected_gene_set.tsv'}")
    print(f"  {root / '04_refinement' / 'added_features.tsv'}")
    print(f"  {root / '04_refinement' / 'missing_gene_candidates.tsv'}")
    print(f"  {root / '04_refinement' / 'cds_refinement_candidates.tsv'}")
    if lc_dir is not None:
        print(f"  {lc_dir / 'audit_log.jsonl'}")
        print(f"  {lc_dir / 'summary.tsv'}")
        if lc_mode == "apply":
            print(f"  {lc_dir / 'repaired.gb'}")
    print(f"  {qc_dir / 'gene_qc.tsv'}")
    print(f"  {qc_dir / 'problematic_features.tsv'}")
    print(f"  {qc_dir / 'intergenic_regions.tsv'}")
    print(f"  {qc_dir / 'diagnostic_summary.md'}")
    if fm_dir is not None:
        print(f"  {fm_dir / 'final_molecule.gb'}")
        print(f"  {fm_dir / 'final_molecule_report.md'}")
    if report is not None:
        print(f"  {report}")

def cmd_report(args):
    config = load_config(args.config)
    print(write_report(config, Path(args.config), outdir_from_config(config)))


def cmd_fetch_reference(args):
    prov = fetch_reference(args.taxon, Path(args.out), args.email, args.api_key, args.genetic_code)
    print(f"Reference: {prov['accession']} {prov['organism']} ({prov['length_bp']:,} bp, "
          f"{'RefSeq' if prov['refseq'] else 'GenBank'})")
    print(f"  closest node with a valid mitogenome: {prov['found_at_node']} "
          f"({prov['found_at_rank']}); {len(prov['refused_before_it'])} closer record(s) refused")
    if prov["absent_genes"]:
        print(f"  absent, as in all {prov['records_inspected']} records inspected: "
              f"{', '.join(prov['absent_genes'])} (not expected in the sample)")
    print(f"  {prov['gb_path']}")
    print(f"  {Path(prov['gb_path']).with_suffix('.provenance.json')}")
    print(f"Set input.reference_gb: {prov['gb_path']}")


def build_parser():
    p = argparse.ArgumentParser(prog="mitocurator", description="MitoCurator v0.1-dev")
    sub = p.add_subparsers(dest="command", required=True)

    p_check = sub.add_parser("check-tools", help="Check external tools configured in config.yaml")
    p_check.add_argument("--config", required=True)
    p_check.set_defaults(func=cmd_check_tools)

    p_diag = sub.add_parser("diagnose", help="Run gene-level diagnostic report")
    p_diag.add_argument("--config", required=True)
    p_diag.set_defaults(func=cmd_diagnose)

    p_rot = sub.add_parser("rotate", help="Rotate annotated GenBank to user-defined gene")
    p_rot.add_argument("--config", required=True)
    p_rot.set_defaults(func=cmd_rotate)

    p_run = sub.add_parser("run", help="Run initial all-in-one diagnostic workflow")
    p_run.add_argument("--config", required=True)
    p_run.set_defaults(func=cmd_run)

    p_pol = sub.add_parser("polish", help="Polish raw assembly FASTA with HiFi and/or Illumina reads")
    p_pol.add_argument("--config", required=True)
    p_pol.add_argument("--input", default=None,
                       help="Raw assembly FASTA (overrides polish.assembly_fasta in config)")
    p_pol.set_defaults(func=cmd_polish)

    p_fm = sub.add_parser("final-molecule", help="Prepare final GenBank/FASTA and annotate A+T-rich region")
    p_fm.add_argument("--config", required=True)
    p_fm.set_defaults(func=cmd_final_molecule)

    p_ref = sub.add_parser("fetch-reference",
                           help="Download the closest species' complete mitogenome from NCBI")
    p_ref.add_argument("--taxon", required=True, help="Scientific name or NCBI TaxID")
    p_ref.add_argument("--out", required=True, help="GenBank file to write")
    p_ref.add_argument("--email", default=None, help="Contact e-mail NCBI asks Entrez clients for")
    p_ref.add_argument("--api-key", default=None, help="NCBI API key (or env NCBI_API_KEY)")
    p_ref.add_argument("--genetic-code", type=int, default=None,
                       help="Used only for CDS whose record has no /transl_table")
    p_ref.set_defaults(func=cmd_fetch_reference)

    p_rep = sub.add_parser("report", help="Write the HTML report for an existing run directory")
    p_rep.add_argument("--config", required=True)
    p_rep.set_defaults(func=cmd_report)

    return p

def main():
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
