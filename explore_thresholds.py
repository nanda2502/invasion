from __future__ import annotations

import argparse
import math
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import numpy as np
from tqdm import tqdm

from model import Params, aggregate_results, one_grid_run, write_csv


def parse_float_list(value: str) -> list[float]:
    if value.strip().lower() in {"none", "na", "null", ""}:
        return []
    return [float(part.strip()) for part in value.split(",") if part.strip()]


def threshold_from_rows(rows: list[dict[str, float]]) -> tuple[float, float, float]:
    ordered = sorted(rows, key=lambda row: row["prop_conformists"])
    first_s = float(ordered[0]["S_mean"])
    last_s = float(ordered[-1]["S_mean"])

    for left, right in zip(ordered, ordered[1:]):
        x0 = float(left["prop_conformists"])
        x1 = float(right["prop_conformists"])
        y0 = float(left["S_mean"])
        y1 = float(right["S_mean"])

        if y0 == 0.0:
            return x0, first_s, last_s
        if (y0 > 0 and y1 < 0) or (y0 < 0 and y1 > 0):
            threshold = x0 + (0.0 - y0) * (x1 - x0) / (y1 - y0)
            return threshold, first_s, last_s

    return math.nan, first_s, last_s


def summarise_thresholds(results: list[dict[str, float]]) -> list[dict[str, float]]:
    groups: dict[tuple[str, float], list[dict[str, float]]] = {}
    for row in results:
        key = (str(row["sweep"]), float(row["sweep_value"]))
        groups.setdefault(key, []).append(row)

    summary: list[dict[str, float]] = []
    for (sweep, sweep_value), rows in sorted(groups.items()):
        threshold, rare_s, common_s = threshold_from_rows(rows)
        first = rows[0]
        summary.append(
            {
                "sweep": sweep,
                "sweep_value": sweep_value,
                "threshold_prop_conformists": threshold,
                "rare_type_S": rare_s,
                "common_type_S": common_s,
                "rare_type_advantage": rare_s > 0.0,
                "crosses_zero": math.isfinite(threshold),
                "rho": first["rho"],
                "rep_size_prop": first["rep_size_prop"],
                "lambda": first["lambda"],
            }
        )

    return summary


def make_conditions(args: argparse.Namespace) -> list[tuple[str, float, Params]]:
    baseline = Params(
        steps_warmup=args.steps_warmup,
        steps=args.steps,
        n=args.n,
        k=args.k,
        rep_size_prop=args.rep_size_prop,
        alpha=args.alpha,
        beta=args.beta,
        mu=args.mu,
        rho=args.rho,
        lambda_=args.lambda_,
        record_every=args.record_every,
    )

    conditions: list[tuple[str, float, Params]] = []
    for rho in args.rho_values:
        conditions.append(("rho", rho, replace(baseline, rho=rho)))
    for rep_size_prop in args.rep_size_prop_values:
        conditions.append(("rep_size_prop", rep_size_prop, replace(baseline, rep_size_prop=rep_size_prop)))
    for lambda_ in args.lambda_values:
        conditions.append(("lambda", lambda_, replace(baseline, lambda_=lambda_)))
    return conditions


def build_tasks(conditions: list[tuple[str, float, Params]], reps: int) -> list[tuple[str, float, Params, int, int]]:
    props = np.linspace(0.001, 0.999, 21)
    tasks: list[tuple[str, float, Params, int, int]] = []

    for condition_idx, (sweep, sweep_value, params) in enumerate(conditions, start=1):
        for prop_idx, prop_conformists in enumerate(props, start=1):
            for rep in range(1, reps + 1):
                seed = 1_000_000 + condition_idx * 10_000 + prop_idx * 100 + rep
                local_params = replace(params, prop_conformists=float(prop_conformists))
                tasks.append((sweep, sweep_value, local_params, rep, seed))

    return tasks


def run_task(task: tuple[str, float, Params, int, int]) -> dict[str, float]:
    sweep, sweep_value, params, rep, seed = task
    row = one_grid_run((params, rep, seed))
    row["sweep"] = sweep
    row["sweep_value"] = sweep_value
    return row


def aggregate_with_sweep(rep_rows: list[dict[str, float]]) -> list[dict[str, float]]:
    grouped: dict[tuple[str, float], list[dict[str, float]]] = {}
    for row in rep_rows:
        key = (str(row["sweep"]), float(row["sweep_value"]))
        grouped.setdefault(key, []).append(row)

    results: list[dict[str, float]] = []
    for (sweep, sweep_value), rows in grouped.items():
        aggregated = aggregate_results(rows)
        for row in aggregated:
            row["sweep"] = sweep
            row["sweep_value"] = sweep_value
            results.append(row)

    return sorted(results, key=lambda row: (row["sweep"], row["sweep_value"], row["prop_conformists"]))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Explore coexistence thresholds one parameter at a time.")
    parser.add_argument("--output", type=Path, default=Path("threshold_sweeps.csv"))
    parser.add_argument("--summary-output", type=Path, default=Path("threshold_summary.csv"))
    parser.add_argument("--rep-output", type=Path, default=None)
    parser.add_argument("--workers", type=int, default=min(15, os.cpu_count() or 1))
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--steps-warmup", type=int, default=50_000)
    parser.add_argument("--steps", type=int, default=100_000)
    parser.add_argument("--n", type=int, default=1_000)
    parser.add_argument("--k", type=int, default=12)
    parser.add_argument("--rep-size-prop", type=float, default=0.25)
    parser.add_argument("--alpha", type=float, default=2.0)
    parser.add_argument("--beta", type=float, default=2.0)
    parser.add_argument("--mu", type=float, default=0.05)
    parser.add_argument("--rho", type=float, default=0.167)
    parser.add_argument("--lambda", dest="lambda_", type=float, default=0.0)
    parser.add_argument("--record-every", type=int, default=50)
    parser.add_argument("--rho-values", type=parse_float_list, default=parse_float_list("0.1,0.13,0.167,0.2,0.25"))
    parser.add_argument(
        "--rep-size-prop-values",
        type=parse_float_list,
        default=parse_float_list("0.167,0.25,0.333,0.5"),
    )
    parser.add_argument("--lambda-values", type=parse_float_list, default=parse_float_list("0,0.00005,0.0002,0.001,0.002"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    conditions = make_conditions(args)
    tasks = build_tasks(conditions, args.reps)

    rep_rows: list[dict[str, float]] = []
    if args.workers == 1:
        for task in tqdm(tasks, desc="Sweep simulations"):
            rep_rows.append(run_task(task))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            futures = [executor.submit(run_task, task) for task in tasks]
            for future in tqdm(as_completed(futures), total=len(futures), desc="Sweep simulations"):
                rep_rows.append(future.result())

    results = aggregate_with_sweep(rep_rows)
    summary = summarise_thresholds(results)
    write_csv(args.output, results)
    write_csv(args.summary_output, summary)

    if args.rep_output is not None:
        write_csv(
            args.rep_output,
            sorted(rep_rows, key=lambda row: (row["sweep"], row["sweep_value"], row["prop_conformists"], row["rep"])),
        )

    print(f"Wrote {len(results)} rows to {args.output}")
    print(f"Wrote {len(summary)} rows to {args.summary_output}")


if __name__ == "__main__":
    main()
