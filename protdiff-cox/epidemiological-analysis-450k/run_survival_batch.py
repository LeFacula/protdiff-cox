#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


def find_project_root(marker: str = "ReadME.md") -> Path:
    current = Path.cwd().resolve()
    for candidate in [current, *current.parents]:
        if (candidate / marker).exists():
            return candidate
    raise FileNotFoundError(f"Unable to locate project root by marker: {marker}")


def read_disease_codes(summary_csv: Path, disease_column: str) -> list[str]:
    if not summary_csv.exists():
        raise FileNotFoundError(f"Summary CSV not found: {summary_csv}")

    codes: list[str] = []
    seen: set[str] = set()

    with summary_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or disease_column not in reader.fieldnames:
            raise ValueError(
                f"Column '{disease_column}' not found in {summary_csv}. "
                f"Available columns: {reader.fieldnames}"
            )

        for row in reader:
            raw_code = (row.get(disease_column) or "").strip()
            if not raw_code or raw_code in seen:
                continue
            seen.add(raw_code)
            codes.append(raw_code)

    if not codes:
        raise ValueError(f"No disease codes loaded from column '{disease_column}'.")

    return codes


def filter_codes(codes: Iterable[str], only: list[str] | None, limit: int | None) -> list[str]:
    out = list(codes)
    if only:
        only_set = {x.strip() for x in only if x.strip()}
        out = [x for x in out if x in only_set]
    if limit is not None:
        out = out[:limit]
    return out


def is_completed(project_root: Path, disease_code: str) -> bool:
    result_dir = project_root / "result" / "survival-analysis-450k-v3" / disease_code
    required = [
        result_dir / f"{disease_code}_summary.csv",
        result_dir / f"{disease_code}_boot_vectors.csv",
        result_dir / f"{disease_code}_m2_virtual_coefficients.csv",
        result_dir / f"{disease_code}_patient_predictions.csv",
        result_dir / f"{disease_code}_model_performance_differences.csv",
    ]
    return all(path.exists() and path.stat().st_size > 0 for path in required)


@dataclass
class RunResult:
    disease_code: str
    return_code: int
    log_file: Path


def run_one(
    project_root: Path,
    rscript_bin: str,
    r_script: Path,
    disease_code: str,
    logs_dir: Path,
    dry_run: bool,
) -> RunResult:
    cmd = [rscript_bin, str(r_script), disease_code]
    log_file = logs_dir / f"{disease_code}.log"

    if dry_run:
        print("[DRY-RUN]", " ".join(cmd))
        return RunResult(disease_code=disease_code, return_code=0, log_file=log_file)

    proc = subprocess.run(
        cmd,
        cwd=str(project_root),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    log_file.write_text(proc.stdout or "", encoding="utf-8")
    return RunResult(disease_code=disease_code, return_code=proc.returncode, log_file=log_file)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Batch scheduler for survival_analysis_pipeline-xgboost.R"
    )
    parser.add_argument(
        "--summary-csv",
        default="data/diagnose_summary.csv",
        help="Path to diagnose summary CSV (default: data/diagnose_summary.csv)",
    )
    parser.add_argument(
        "--r-script",
        default="protdiff-cox/epidemiological-analysis-450k/survival_analysis_pipeline-xgboost.R",
        help="Path to the R pipeline script",
    )
    parser.add_argument(
        "--disease-column",
        default="disease_short_name",
        help="CSV column name containing disease abbreviation/code",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Number of concurrent R jobs (default: 1)",
    )
    parser.add_argument(
        "--only",
        nargs="*",
        default=None,
        help="Only run these disease codes, e.g. --only AF diabetes_t2",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Only run the first N disease codes after filtering",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands without executing",
    )
    parser.add_argument(
        "--stop-on-error",
        action="store_true",
        help="Stop immediately on first failure (only applies when workers=1)",
    )
    parser.add_argument(
        "--rscript-bin",
        default="Rscript",
        help="Rscript executable name or absolute path",
    )
    parser.add_argument(
        "--skip-completed",
        action="store_true",
        help=(
            "Skip diseases that already have completed outputs "
            "(<disease>_summary.csv, <disease>_boot_vectors.csv, "
            "<disease>_m2_virtual_coefficients.csv, <disease>_patient_predictions.csv, "
            "<disease>_model_performance_differences.csv)"
        ),
    )
    args = parser.parse_args()

    project_root = find_project_root()
    summary_csv = (project_root / args.summary_csv).resolve()
    r_script = (project_root / args.r_script).resolve()

    if not r_script.exists():
        print(f"[ERROR] R script not found: {r_script}", file=sys.stderr)
        return 2

    all_codes = read_disease_codes(summary_csv, args.disease_column)
    selected_codes = filter_codes(all_codes, args.only, args.limit)

    skipped_codes: list[str] = []
    if args.skip_completed:
        pending_codes: list[str] = []
        for code in selected_codes:
            if is_completed(project_root, code):
                skipped_codes.append(code)
            else:
                pending_codes.append(code)
        selected_codes = pending_codes

    if not selected_codes:
        if skipped_codes:
            print("No pending disease codes. All selected diseases appear completed.")
            print(f"Skipped as completed: {len(skipped_codes)}")
            return 0
        print("[ERROR] No disease codes selected after filtering.", file=sys.stderr)
        return 2

    logs_dir = project_root / "result" / "survival-analysis-450k-xgboost" / "batch-logs"
    logs_dir.mkdir(parents=True, exist_ok=True)

    print(f"Total disease codes in CSV: {len(all_codes)}")
    print(f"Selected disease codes to run: {len(selected_codes)}")
    if args.skip_completed:
        print(f"Skipped completed disease codes: {len(skipped_codes)}")
    print(f"R script: {r_script}")
    print(f"Logs directory: {logs_dir}")

    results: list[RunResult] = []
    workers = max(1, args.workers)

    if workers == 1:
        for idx, code in enumerate(selected_codes, start=1):
            print(f"[{idx}/{len(selected_codes)}] Running {code} ...")
            result = run_one(
                project_root=project_root,
                rscript_bin=args.rscript_bin,
                r_script=r_script,
                disease_code=code,
                logs_dir=logs_dir,
                dry_run=args.dry_run,
            )
            results.append(result)

            status = "OK" if result.return_code == 0 else "FAILED"
            print(f"[{idx}/{len(selected_codes)}] {code}: {status} (log: {result.log_file})")

            if args.stop_on_error and result.return_code != 0:
                break
    else:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            future_map = {
                executor.submit(
                    run_one,
                    project_root,
                    args.rscript_bin,
                    r_script,
                    code,
                    logs_dir,
                    args.dry_run,
                ): code
                for code in selected_codes
            }

            finished = 0
            total = len(future_map)
            for future in as_completed(future_map):
                finished += 1
                result = future.result()
                results.append(result)
                status = "OK" if result.return_code == 0 else "FAILED"
                print(f"[{finished}/{total}] {result.disease_code}: {status} (log: {result.log_file})")

    failed = [r for r in results if r.return_code != 0]
    succeeded = [r for r in results if r.return_code == 0]

    print("\n===== Batch Summary =====")
    print(f"Success: {len(succeeded)}")
    print(f"Failed: {len(failed)}")
    if failed:
        print("Failed disease codes:")
        for item in failed:
            print(f" - {item.disease_code} (log: {item.log_file})")
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
