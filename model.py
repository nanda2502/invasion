from __future__ import annotations

import argparse
import csv
import math
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from tqdm import tqdm


SUMMARY_METRICS = (
    "G_C",
    "G_P",
    "S",
    "mean_repertoire_size",
    "prop_empty",
    "prop_full",
    "mean_payoff_in_repertoires",
    "payoff_freq_corr",
    "payoff_freq_rank_corr",
    "payoff_freq_slope",
    "top_quartile_slot_share",
    "max_freq",
    "entropy",
)

PARAM_COLUMNS = (
    "steps_warmup",
    "steps",
    "n",
    "k",
    "rep_size_prop",
    "prop_conformists",
    "alpha",
    "beta",
    "mu",
    "rho",
    "lambda",
    "record_every",
)


@dataclass(frozen=True)
class Params:
    steps_warmup: int = 50_000
    steps: int = 100_000
    n: int = 1_000
    k: int = 8
    rep_size_prop: float = 1.0
    prop_conformists: float = 0.5
    alpha: float = 2.0
    beta: float = 2.0
    mu: float = 0.05
    rho: float = 0.1
    lambda_: float = 0.00005
    record_every: int = 50

    @property
    def max_repertoire_size(self) -> int:
        return min(self.k, max(0, math.floor(self.rep_size_prop * self.k)))


def params_row(params: Params) -> dict[str, float | int]:
    return {
        "steps_warmup": params.steps_warmup,
        "steps": params.steps,
        "n": params.n,
        "k": params.k,
        "rep_size_prop": params.rep_size_prop,
        "prop_conformists": params.prop_conformists,
        "alpha": params.alpha,
        "beta": params.beta,
        "mu": params.mu,
        "rho": params.rho,
        "lambda": params.lambda_,
        "record_every": params.record_every,
    }


def normalise_or_uniform(weights: np.ndarray) -> np.ndarray:
    total = float(weights.sum())
    if not math.isfinite(total) or total <= 0.0:
        return np.full(weights.shape, 1.0 / len(weights), dtype=np.float64)
    return weights / total


def weighted_choice(options: np.ndarray, weights: np.ndarray, rng: np.random.Generator) -> int:
    probs = normalise_or_uniform(weights)
    return int(rng.choice(options, p=probs))


def turnover_payoffs_adjacent(payoffs: np.ndarray, rng: np.random.Generator) -> None:
    payoff_order = np.argsort(payoffs, kind="stable")
    adjacent_rank = int(rng.integers(0, len(payoffs) - 1))
    trait_a = payoff_order[adjacent_rank]
    trait_b = payoff_order[adjacent_rank + 1]
    payoffs[trait_a], payoffs[trait_b] = payoffs[trait_b], payoffs[trait_a]


def make_mask_lookup(k: int) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    mask_count = 1 << k
    bits = np.zeros((mask_count, k), dtype=np.uint8)
    absent_by_mask: list[np.ndarray] = []

    for mask in range(mask_count):
        present = np.array([(mask >> trait) & 1 for trait in range(k)], dtype=np.uint8)
        bits[mask] = present
        absent_by_mask.append(np.flatnonzero(present == 0))

    return bits, bits.sum(axis=1), absent_by_mask


def mask_dtype(k: int) -> np.dtype:
    if k <= 8:
        return np.dtype(np.uint8)
    if k <= 16:
        return np.dtype(np.uint16)
    if k <= 32:
        return np.dtype(np.uint32)
    if k <= 64:
        return np.dtype(np.uint64)
    raise ValueError("k must be 64 or smaller when repertoires are stored as bitmasks")


def calc_selection_gradient(
    freqs: np.ndarray,
    payoffs: np.ndarray,
    alpha: float,
    beta: float,
) -> tuple[float, float, float]:
    c_weights = normalise_or_uniform(freqs ** alpha)
    p_weights = normalise_or_uniform(freqs * (payoffs ** beta))
    g_c = float(np.dot(c_weights, payoffs))
    g_p = float(np.dot(p_weights, payoffs))
    return g_c, g_p, g_c - g_p


def finite_corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2:
        return math.nan
    x_centered = x - x.mean()
    y_centered = y - y.mean()
    denom = float(np.linalg.norm(x_centered) * np.linalg.norm(y_centered))
    if denom <= 0.0:
        return math.nan
    return float(np.dot(x_centered, y_centered) / denom)


def payoff_frequency_metrics(
    freqs: np.ndarray,
    trait_counts: np.ndarray,
    payoffs: np.ndarray,
    total_known: int,
) -> dict[str, float]:
    payoff_freq_corr = finite_corr(payoffs, freqs)
    payoff_ranks = np.argsort(np.argsort(payoffs, kind="stable"), kind="stable").astype(np.float64)
    payoff_freq_rank_corr = finite_corr(payoff_ranks, freqs)

    payoff_var = float(np.dot(payoffs - payoffs.mean(), payoffs - payoffs.mean()))
    if payoff_var <= 0.0:
        payoff_freq_slope = math.nan
    else:
        payoff_freq_slope = float(np.dot(payoffs - payoffs.mean(), freqs - freqs.mean()) / payoff_var)

    if total_known == 0:
        top_quartile_slot_share = math.nan
    else:
        top_n = max(1, math.ceil(len(payoffs) / 4))
        top_traits = np.argsort(payoffs, kind="stable")[-top_n:]
        top_quartile_slot_share = float(trait_counts[top_traits].sum() / total_known)

    return {
        "payoff_freq_corr": payoff_freq_corr,
        "payoff_freq_rank_corr": payoff_freq_rank_corr,
        "payoff_freq_slope": payoff_freq_slope,
        "top_quartile_slot_share": top_quartile_slot_share,
    }


def record_metrics(
    repertoires: np.ndarray,
    mask_counts: np.ndarray,
    trait_counts: np.ndarray,
    payoffs: np.ndarray,
    params: Params,
    bits_by_mask: np.ndarray,
    sizes_by_mask: np.ndarray,
) -> dict[str, float]:
    freqs = trait_counts / params.n
    repertoire_sizes = sizes_by_mask[repertoires]
    max_repertoire_size = params.max_repertoire_size
    total_known = int(trait_counts.sum())
    positive_freqs = freqs[freqs > 0]
    g_c, g_p, s = calc_selection_gradient(
        freqs=freqs,
        payoffs=payoffs,
        alpha=params.alpha,
        beta=params.beta,
    )
    ecology = payoff_frequency_metrics(
        freqs=freqs,
        trait_counts=trait_counts,
        payoffs=payoffs,
        total_known=total_known,
    )

    if total_known == 0:
        mean_payoff = math.nan
    else:
        payoff_total = float(np.dot(mask_counts, bits_by_mask @ payoffs))
        mean_payoff = payoff_total / total_known

    return {
        "S": s,
        "mean_repertoire_size": float(repertoire_sizes.mean()),
        "prop_empty": float(mask_counts[0] / params.n),
        "prop_full": float(np.mean(repertoire_sizes == max_repertoire_size)),
        "mean_payoff_in_repertoires": mean_payoff,
        **ecology,
        "max_freq": float(freqs.max()),
        "entropy": float(-np.dot(positive_freqs, np.log(positive_freqs))) if len(positive_freqs) else 0.0,
        "G_C": g_c,
        "G_P": g_p,
    }


def summarise_records(records: list[dict[str, float]]) -> dict[str, float]:
    summary: dict[str, float] = {}
    for metric in SUMMARY_METRICS:
        values = np.array([record[metric] for record in records], dtype=np.float64)
        finite = values[np.isfinite(values)]
        summary[metric] = float(finite.mean()) if len(finite) else math.nan
    return summary


def run_simulation(params: Params, seed: int) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    bits_by_mask, sizes_by_mask, absent_by_mask = make_mask_lookup(params.k)

    repertoires = np.zeros(params.n, dtype=mask_dtype(params.k))
    mask_counts = np.zeros(1 << params.k, dtype=np.int64)
    mask_counts[0] = params.n
    trait_counts = np.zeros(params.k, dtype=np.int64)

    is_conformist = rng.random(params.n) < params.prop_conformists
    payoffs = np.linspace(0.0, 2.0, params.k, dtype=np.float64)

    total_steps = params.steps_warmup + params.steps
    max_repertoire_size = params.max_repertoire_size
    records: list[dict[str, float]] = []

    for step in range(1, total_steps + 1):
        if rng.random() < params.lambda_:
            turnover_payoffs_adjacent(payoffs, rng)

        agent_idx = int(rng.integers(0, params.n))
        old_mask = int(repertoires[agent_idx])
        absent = absent_by_mask[old_mask]
        trait_idx: int | None = None

        if sizes_by_mask[old_mask] < max_repertoire_size and len(absent) > 0:
            if rng.random() < params.mu:
                trait_idx = int(rng.choice(absent))
            elif is_conformist[agent_idx]:
                freqs = trait_counts / params.n
                trait_idx = weighted_choice(absent, freqs[absent] ** params.alpha, rng)
            else:
                freqs = trait_counts / params.n
                weights = freqs[absent] * (payoffs[absent] ** params.beta)
                trait_idx = weighted_choice(absent, weights, rng)

        if trait_idx is not None:
            bit = 1 << trait_idx
            if (old_mask & bit) == 0:
                new_mask = old_mask | bit
                repertoires[agent_idx] = new_mask
                mask_counts[old_mask] -= 1
                mask_counts[new_mask] += 1
                trait_counts[trait_idx] += 1
                old_mask = new_mask

        if rng.random() < params.rho and old_mask != 0:
            repertoires[agent_idx] = 0
            mask_counts[old_mask] -= 1
            mask_counts[0] += 1
            trait_counts -= bits_by_mask[old_mask]

        if step > params.steps_warmup and step % params.record_every == 0:
            records.append(
                record_metrics(
                    repertoires=repertoires,
                    mask_counts=mask_counts,
                    trait_counts=trait_counts,
                    payoffs=payoffs,
                    params=params,
                    bits_by_mask=bits_by_mask,
                    sizes_by_mask=sizes_by_mask,
                )
            )

    return summarise_records(records)


def one_grid_run(args: tuple[Params, int, int]) -> dict[str, float]:
    params, rep, seed = args
    out = run_simulation(params, seed)
    out.update(params_row(params))
    out.update({"rep": rep, "seed": seed})
    return out


def finite_mean_and_se(values: list[float]) -> tuple[float, float]:
    arr = np.array(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return math.nan, math.nan
    mean = float(arr.mean())
    se = float(arr.std(ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else math.nan
    return mean, se


def aggregate_results(rep_rows: list[dict[str, float]]) -> list[dict[str, float]]:
    grouped: dict[tuple[float, ...], list[dict[str, float]]] = {}
    for row in rep_rows:
        key = tuple(row[column] for column in PARAM_COLUMNS)
        grouped.setdefault(key, []).append(row)

    results: list[dict[str, float]] = []
    for key, rows in sorted(grouped.items()):
        result = dict(zip(PARAM_COLUMNS, key))
        for metric in SUMMARY_METRICS:
            mean, se = finite_mean_and_se([row[metric] for row in rows])
            result[f"{metric}_mean"] = mean
            result[f"{metric}_se"] = se
        results.append(result)

    return results


def write_csv(path: Path, rows: list[dict[str, float]]) -> None:
    if not rows:
        raise ValueError("No rows to write")

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def build_grid(params: Params, reps: int) -> list[tuple[Params, int, int]]:
    props = np.linspace(0.001, 0.999, 21)
    tasks: list[tuple[Params, int, int]] = []
    row_number = 0

    for prop_conformists in props:
        for rep in range(1, reps + 1):
            row_number += 1
            local_params = replace(params, prop_conformists=float(prop_conformists))
            tasks.append((local_params, rep, 1000 + row_number))

    return tasks


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Fast Python version of model.R.")
    parser.add_argument("--output", type=Path, default=Path("results.csv"))
    parser.add_argument("--rep-output", type=Path, default=None)
    parser.add_argument("--workers", type=int, default=min(15, os.cpu_count() or 1))
    parser.add_argument("--reps", type=int, default=10)
    parser.add_argument("--steps-warmup", type=int, default=50_000)
    parser.add_argument("--steps", type=int, default=100_000)
    parser.add_argument("--n", type=int, default=1_000)
    parser.add_argument("--k", type=int, default=8)
    parser.add_argument("--rep-size-prop", type=float, default=1.0)
    parser.add_argument("--alpha", type=float, default=2.0)
    parser.add_argument("--beta", type=float, default=2.0)
    parser.add_argument("--mu", type=float, default=0.05)
    parser.add_argument("--rho", type=float, default=0.1)
    parser.add_argument("--lambda", dest="lambda_", type=float, default=0.00005)
    parser.add_argument("--record-every", type=int, default=50)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    params = Params(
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
    tasks = build_grid(params, args.reps)

    rep_rows: list[dict[str, float]] = []
    if args.workers == 1:
        for task in tqdm(tasks, desc="Simulations"):
            rep_rows.append(one_grid_run(task))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            futures = [executor.submit(one_grid_run, task) for task in tasks]
            for future in tqdm(as_completed(futures), total=len(futures), desc="Simulations"):
                rep_rows.append(future.result())

    results = aggregate_results(rep_rows)
    write_csv(args.output, results)
    if args.rep_output is not None:
        write_csv(args.rep_output, sorted(rep_rows, key=lambda r: (r["prop_conformists"], r["rep"])))

    print(f"Wrote {len(results)} rows to {args.output}")
    if args.rep_output is not None:
        print(f"Wrote {len(rep_rows)} replicate rows to {args.rep_output}")


if __name__ == "__main__":
    main()
