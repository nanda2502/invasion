# Exploration log

## 2026-07-03 00:41 +02:00

### Prompt and orientation

I read `C:\Users\Nanda\Downloads\agents.md`, which frames the project as an
exploration of how social learning strategies shape the informational ecology in
which they are selected.

The current central mechanism is:

- Payoff-biased learners selectively acquire high-payoff traits.
- With many possible traits and restricted repertoire capacity, that selectivity
  turns individual learning into population-level filtering.
- The resulting trait frequencies become informative about payoff.
- Rare conformists can exploit that public frequency signal.
- If conformists become common, selective filtering weakens, the payoff-frequency
  association decays, and payoff-biased learning is favored again.

This is a negative-frequency-dependent coexistence story, not a claim that
conformity has direct payoff access.

### Repository map

Current files:

- `model.py`: fast Python/NumPy ABM; this appears to be the current main model.
- `abm.R`: readable R version of the same repertoire model.
- `model.R`: R driver that calls `model.py` and plots `results.csv`.
- `explore_thresholds.py`: parameter sweep wrapper around `model.py`; summarizes
  where the selection gradient crosses zero.
- `results.csv`: current grid over conformist frequency for `K = 16`,
  `rep_size_prop = 0.25`.
- `threshold_sweeps.csv`, `threshold_summary.csv`,
  `threshold_summary_all.csv`, `threshold_rep_size_extra*.csv`: existing sweep
  outputs for `K = 12` and related threshold checks.
- `main.cpp`, `four_class.cpp`, `invasion_analysis.R`: analytical/scaffolding
  work around trajectory classification and reduced models; these look adjacent
  to the current ABM story rather than the main live model.
- `requirements.txt`: `numpy` and `tqdm`.

Git status showed many files as untracked and a few modified (`.gitignore`,
`invasion_analysis.R`, `main.cpp`). I treated the tree as live working material
and did not clean or revert anything.

### Current model notes

In `model.py`:

- `Params.max_repertoire_size` maps `rep_size_prop * k` to an integer repertoire
  cap.
- Repertoires are bitmasks, with precomputed mask bits, sizes, and absent traits.
- Agents can add a trait only if their current repertoire has spare capacity.
- Innovation chooses uniformly among absent traits with probability `mu`.
- Conformists choose absent traits proportional to current frequency raised to
  `alpha`.
- Payoff-biased learners choose absent traits proportional to frequency times
  payoff raised to `beta`.
- Agents reset to an empty repertoire with probability `rho`.
- Payoff turnover is optional adjacent rank swapping with probability `lambda`.
- The recorded selection gradient is a prospective comparison:
  `S = G_C - G_P`, where both strategies are evaluated against the current
  population ecology rather than by realized lifetime reproduction.

This last point is important for explanation: the resident population creates the
ecology, and `S` asks which learning rule would do better when sampling from that
ecology.

### Existing output checks

From `results.csv` (`K = 16`, `rep_size_prop = 0.25`, so `L = 4`):

- At rare conformity (`p = 0.001`), `S_mean = 0.0143`.
- At common conformity (`p = 0.999`), `S_mean = -0.4511`.
- Mean repertoire size barely changes (`2.8998` to `2.8967`).
- Proportion full barely changes (`0.5872` to `0.5863`).
- Mean payoff in repertoires falls strongly (`1.7075` to `1.1162`).
- Entropy falls strongly (`2.4496` to `1.5727`).
- Max frequency rises slightly (`0.6713` to `0.7061`).

Correlations with conformist frequency in `results.csv`:

- `S_mean`: `-0.844`
- `G_C_mean`: `-0.827`
- `G_P_mean`: `-0.781`
- `mean_payoff_in_repertoires_mean`: `-0.807`
- `max_freq_mean`: `0.926`
- `entropy_mean`: `-0.969`
- `mean_repertoire_size_mean`: `-0.096`
- `prop_full_mean`: `-0.058`

Interpretation: the sign change is not mainly about repertoire size changing.
The stronger signal is that the composition and payoff content of repertoires
change as conformists become common. The system can become more concentrated
without being better aligned with payoff.

From `threshold_summary_all.csv`:

- Payoff turnover:
  - `lambda = 0`, `0.00005`, `0.0002`: rare conformity is favored and `S`
    crosses zero.
  - `lambda = 0.001`, `0.002`: rare conformity is not favored and there is no
    crossing.
- Repertoire size:
  - `rep_size_prop = 0.083334`, `0.167`, `0.25`, `0.333`: rare conformity is
    favored and `S` crosses zero.
  - `rep_size_prop = 0.416667`, `0.5`: rare conformity is not favored and there
    is no crossing.
- Reset rate:
  - All tested `rho` values from `0.1` to `0.25` cross zero, with thresholds
    roughly between `0.21` and `0.30`.

This is consistent with the brief: restricted repertoires are central; too much
turnover disrupts the public signal; reset rate matters but does not seem to be
the primary knife edge over the tested range.

### Conceptual synthesis

The most useful current description may be:

> Payoff-biased learning creates an ecology in which trait frequency is partly a
> public record of previous payoff-biased filtering. Conformity is favored when
> that record is reliable enough that commonness is a cheaper or stronger cue
> than direct payoff bias. But conformity consumes the informational ecology it
> exploits: as conformists become common, frequency is increasingly generated by
> frequency copying rather than payoff filtering, so the frequency-payoff
> association decays.

The phrase "repertoire bottleneck" seems especially apt. The bottleneck is what
prevents payoff-biased learners from simply acquiring everything. The large trait
space matters because it gives selectivity room to produce a ranked public
frequency distribution rather than immediate fixation on one trait.

### Possible next analyses

1. Add direct measures of the payoff-frequency association.
   - Candidate metrics:
     - Pearson/Spearman correlation between trait payoff and trait frequency.
     - Slope from regressing frequency or log frequency on payoff rank.
     - Payoff concentration among top-ranked traits, e.g. share of all repertoire
       slots occupied by the top 25 percent of payoff traits.
   - This would make the "informational ecology" visible instead of inferred
     from `G_C`, `G_P`, entropy, and mean payoff.

2. Separate concentration from payoff alignment.
   - Current results show max frequency rising while mean payoff falls under
     common conformity.
   - A useful figure could plot:
     - entropy or max frequency,
     - payoff-frequency correlation,
     - `S`,
     all against conformist frequency.
   - This would show that conformity can create concentration that is not
     payoff-informative.

3. Clarify the two-trait bridge.
   - The two-trait model establishes the static condition under which
     conformity can exploit an existing frequency-payoff association.
   - The repertoire model explains how such an association is dynamically
     produced and destroyed.
   - The bridge is: two-trait `F` becomes a many-trait frequency-payoff
     distribution; the key state variable is not one high-payoff trait's
     frequency, but the alignment between payoff rank and population frequency.

4. Explore the `L` window more systematically.
   - Existing sweep suggests very small-to-moderate repertoire caps can work,
     while larger caps fail.
   - It would be useful to express results in integer `L`, not just
     `rep_size_prop`, because `floor(rep_size_prop * K)` creates discrete
     capacity jumps.
   - For example, compare `K = 8, 12, 16, 24` across fixed `L = 1..K`.

5. Check robustness of the rare-conformist advantage.
   - Repeat focal successful cases with more replicates and save replicate-level
     outputs.
   - Pay attention to standard errors near rare conformity, because the positive
     `S` values are real but modest.

6. Consider adding a compact plotting script.
   - `model.R` plots `S`, but a project-facing figure should probably show the
     ecological mechanism directly.
   - A minimal figure set:
     - selection gradient against conformist frequency;
     - payoff-frequency association against conformist frequency;
     - trait frequency profiles for low, intermediate, and high conformist
       resident populations.

### Immediate thought

The cleanest next code change would be to extend `record_metrics` in `model.py`
with one or two payoff-frequency association metrics. That is lower-risk than
adding a new model mechanism and directly supports the conceptual framing in the
brief.

### Environment check

I tried a tiny smoke run with bare `python`, but that environment is missing
`tqdm`. The project virtualenv exists at `.venv/Scripts/python.exe` and has the
expected dependencies:

- `numpy 2.4.6`
- `tqdm 4.68.3`

The following reduced run succeeded through the virtualenv and wrote 21 rows:

```powershell
.\.venv\Scripts\python.exe model.py --workers 1 --reps 1 --steps-warmup 200 --steps 400 --n 100 --k 8 --rep-size-prop 0.25 --output tmp_smoke_results.csv
```

I removed `tmp_smoke_results.csv` afterwards because it was only a smoke-test
artifact.

## 2026-07-03 continued

### Added direct informational-ecology metrics

I extended `model.py` so future runs record direct measures of the
payoff-frequency association:

- `payoff_freq_corr`: Pearson correlation between trait payoff and trait
  frequency.
- `payoff_freq_rank_corr`: Pearson correlation between payoff rank and trait
  frequency. With fixed evenly spaced payoffs this is equivalent to
  `payoff_freq_corr`, but it remains a useful rank-based readout under payoff
  turnover.
- `payoff_freq_slope`: linear slope of trait frequency on payoff.
- `top_quartile_slot_share`: share of all occupied repertoire slots held by the
  top payoff quartile.

These are now included in `SUMMARY_METRICS`, so `model.py` and
`explore_thresholds.py` will automatically write means and standard errors for
them in new CSV outputs.

Why these metrics: the existing outputs showed the mechanism indirectly through
`S`, `mean_payoff_in_repertoires`, entropy, and max frequency. The new metrics
measure the public signal itself: are common traits actually high-payoff traits?

### Verification

I ran:

```powershell
.\.venv\Scripts\python.exe -m py_compile model.py explore_thresholds.py
```

and a reduced smoke run:

```powershell
.\.venv\Scripts\python.exe model.py --workers 1 --reps 1 --steps-warmup 200 --steps 400 --n 100 --k 8 --rep-size-prop 0.25 --output tmp_smoke_results.csv
```

Both succeeded. The smoke CSV had the new columns:

- `payoff_freq_corr_mean`, `payoff_freq_corr_se`
- `payoff_freq_rank_corr_mean`, `payoff_freq_rank_corr_se`
- `payoff_freq_slope_mean`, `payoff_freq_slope_se`
- `top_quartile_slot_share_mean`, `top_quartile_slot_share_se`

I removed `tmp_smoke_results.csv` after checking it.

### Quick diagnostic with new metrics

I ran a short in-memory diagnostic at the focal setting
`K = 12`, `rep_size_prop = 0.25`, so `L = 3`, with `rho = 0.167`,
`lambda = 0`, five replicates per conformist frequency, `n = 500`,
`steps_warmup = 8000`, `steps = 16000`. This is much shorter than the existing
full sweeps, so treat it as a sanity check rather than a final result.

Mean values:

| prop conformists | S | payoff-freq corr | payoff-freq slope | top quartile slot share | mean payoff | entropy |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 0.0120 | 0.8329 | 0.3172 | 0.7876 | 1.7126 | 1.8480 |
| 0.500 | -0.0235 | 0.7598 | 0.3206 | 0.8002 | 1.7167 | 1.5263 |
| 0.999 | -0.2273 | 0.0509 | 0.0224 | 0.2014 | 1.0513 | 1.2187 |

This supports the intended interpretation:

- When payoff-biased learners dominate, the ecology has a strong public
  payoff-frequency signal.
- When conformists dominate, that signal nearly vanishes.
- The top-quartile slot share makes the bottleneck story concrete: under rare
  conformity, most occupied slots are in high-payoff traits; under common
  conformity, they are not.

One interesting wrinkle: the midpoint still has strong payoff-frequency
alignment in this short diagnostic, but `S` is already slightly negative. That
suggests the new ecological metrics are necessary but not sufficient on their
own; the exact selection gradient also depends on how conformity and payoff bias
weight the frequency distribution. This is worth unpacking analytically.

### Next useful step

The next clean exploratory step would be a small plotting script or R update
that reads fresh model output and plots:

- `S_mean` against conformist frequency;
- `payoff_freq_corr_mean` or `top_quartile_slot_share_mean` against conformist
  frequency;
- `mean_payoff_in_repertoires_mean` and entropy as supporting panels.

That would turn the mechanism into a figure: payoff-biased residents create an
informative frequency ecology, while conformist residents degrade it.

## 2026-07-03 plot pass

### Mechanism figure

I generated a focused simulation output with the new ecology metrics:

```powershell
.\.venv\Scripts\python.exe model.py --workers 15 --reps 5 --steps-warmup 8000 --steps 16000 --n 500 --k 12 --rep-size-prop 0.25 --alpha 2 --beta 2 --mu 0.05 --rho 0.167 --lambda 0 --record-every 50 --output ecology_metrics_results.csv --rep-output ecology_metrics_replicates.csv
```

Outputs:

- `ecology_metrics_results.csv`: aggregated means and SEs for 21 conformist
  frequencies.
- `ecology_metrics_replicates.csv`: replicate-level rows.

I added `plot_ecology_metrics.R`, which reads `ecology_metrics_results.csv` and
writes:

- `figures/ecology_metrics.png`
- `figures/ecology_metrics.pdf`

The figure has four panels:

- selection gradient, `G_C - G_P`;
- payoff-frequency alignment;
- top-payoff-quartile slot share;
- mean repertoire payoff.

The plotted pattern is the desired mechanism in visual form. As conformists
become common, `S` becomes negative and the payoff-frequency signal collapses.
The high-payoff slot share and mean repertoire payoff drop in parallel, showing
that frequency copying is no longer preserving the payoff-filtered ecology.

### Note on curve redundancy

After looking at the four-panel plot, the four curves are visually very similar.
I checked the correlations across the plotted conformist-frequency grid:

- `S_mean` vs `payoff_freq_corr_mean`: `0.986`
- `S_mean` vs `top_quartile_slot_share_mean`: `0.959`
- `S_mean` vs `mean_payoff_in_repertoires_mean`: `0.978`
- `payoff_freq_corr_mean` vs `mean_payoff_in_repertoires_mean`: `0.995`

Interpretation: in this focal setting, the system is close to one-dimensional.
As conformists become common, the ecology moves from payoff-aligned frequencies
to non-payoff-aligned frequencies, and all four metrics are downstream of that
same transition.

For a cleaner figure, it may be better to show:

- `S`, the selection outcome;
- one direct payoff-frequency signal metric, probably `payoff_freq_corr` or
  `top_quartile_slot_share`;
- one distribution-shape metric, such as entropy or max frequency, to show that
  concentration and payoff alignment are related but not identical.

## 2026-07-03 compute planning

### Moving to Snellius

Project note from Nanda: the next computational phase is moving to the Snellius
supercomputer, with approximately `160,000` CPU hours available if needed.

This changes the practical exploration strategy. We do not need to be limited to
small local diagnostics or sparse sweeps. A good Snellius-scale pass could:

- run dense grids over `K`, integer repertoire size `L`, `alpha`, `beta`, `rho`,
  `mu`, and `lambda`;
- increase replicates enough to stabilize rare-conformist invasion estimates,
  where `S` can be modest;
- save replicate-level outputs for uncertainty checks, not only aggregated
  means;
- map the coexistence region in terms of integer `L` rather than only
  `rep_size_prop`, since `floor(rep_size_prop * K)` creates discrete capacity
  jumps;
- include the new payoff-frequency ecology metrics in every run so the mechanism
  can be diagnosed across the full parameter space.

Important caution: more CPU is useful, but the first Snellius job should still be
a modest pilot array to confirm paths, package versions, output names, and wall
time estimates before spending the large allocation.
