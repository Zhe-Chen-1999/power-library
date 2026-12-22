# Power library

A record of the power and sample size analyses the group has run, so that when a
new project starts you can find the closest thing we've already done and work
from it rather than from scratch.

## Index

| Study | Outcome | Framework | Arms | Design | Key design features | Code |
|---|---|---|---|---|---|---|
| **CareConnect SMART** (2026)<br><sub>Adaptive strategy for OUD treatment engagement; 6-month buprenorphine retention</sub><br><sub>Zhe Chen</sub> | Binary | frequentist | 2 stages, 4 embedded regimes | SMART, individually randomised at both stages; non-responders are not re-randomised | Three candidate primary aims (stage-1 main effect, stage-2 effect among responders, regime contrast); regime values by the g-formula with delta-method variances; all six pairwise regime contrasts; response rate is the dominant assumption and moves the eight estimands in opposite directions; closed form validated against simulation | [analysis.Rmd](analyses/2026-12_careconnect-smart/analysis.Rmd) |
| **STEP UP** (2026)<br><sub>PAD community screening; GDMT score and daily step count as co-primary outcomes</sub><br><sub>Zhe Chen</sub> | Continuous (one emergent from a medication-level model) | frequentist | 4 (2x2 factorial) | Factorial, individually randomised | Two co-primary marginal main effects, each two-sided 0.05 with no multiplicity adjustment; effect coding so coefficients are marginal main effects; ANCOVA on the 12-month value with the baseline as covariate; HC2 robust SE; medication-level generator for the emergent GDMT score; 10% MCAR dropout; simulation cross-checked against closed form | [analysis.Rmd](analyses/2026-10_stepup-factorial/analysis.Rmd) |
| **PCORI three-arm** (2026)<br><sub>Three-arm pragmatic trial for OUD treatment engagement; retention and proportion of days covered</sub><br><sub>Zhe Chen</sub> | Binary and continuous | frequentist | 3 | Parallel-arm, individually randomised | All three pairwise comparisons at Bonferroni alpha 0.0167, with the design n set by the binding adjacent contrast; analytic power cross-checked against Monte Carlo and exact enumeration; continuous outcome handled as a sensitivity over an unreported SD; rural/urban within-subgroup power and the (underpowered) interaction test | [analysis.Rmd](analyses/2026-09_pcori-3arm-binary/analysis.Rmd) |
| **PARMA** (2025)<br><sub>Pediatric ARDS, high vs low driving pressure; Bayesian time-to-event model for time to hypoxemia resolution</sub><br><sub>Zhe Chen | Time-to-event | Bayesian | 2 | Parallel-arm, individually randomised  | Bayesian survival model with Weibull distribution, fitted in JAGS; death as a competing event; 28-day administrative censoring; posterior probability decision rule | [analysis.Rmd](analyses/2025-09_parma-weibull-bayes/analysis.Rmd) |

> **Two rows, one trial.** *CareConnect SMART* and *PCORI three-arm* are power
> calculations for the same OUD treatment-engagement trial under two different
> proposed designs. Neither supersedes the other: the three-arm version compares
> fixed strategies, the SMART version compares adaptive ones, and they answer
> different questions with different estimands. Pick whichever matches the design
> you are costing.

### Column conventions

| Column | What goes in it |
|---|---|
| **Study** | Trial or grant name, year, a one-line description, and analyst on a second line. |
| **Outcome** | Binary / Continuous / Time-to-event / Ordinal / Count |
| **Framework** | frequentist / Bayesian |
| **Arms** | Number of arms |
| **Design** | Parallel-arm / Cluster-randomised / Stepped-wedge / Crossover, and how randomisation works |
| **Key design features** | The things that determine whether this analysis is worth copying, e.g., clustering and ICC, repeated measures, multiplicity, competing risks, sample size constraints |
| **Code** | Link to the analysis document |

## How the documents are built

**Each analysis is a single self-contained R Markdown file.** Nothing is
`source()`d — the simulation loop, the data-generating model, and the analysis all live in the file you're reading. 
Every function is commented in detail.

They share a common structure:

| Section | What it does |
|---|---|
| The question | Trial overview and design features |
| Assumptions | Every parameter the simulation depends on |
| Machinery | The commented helper functions and model specification |
| Results | Power tables and plots |

## Adding an analysis

1. Find the nearest row in the index and copy that folder. Use `YYYY-MM_slug` so
   it sorts chronologically.

   ```
   cp -r analyses/2026-09_pcori-3arm-binary analyses/2026-11_my-trial
   ```

2. Work through it top to bottom, replacing the numbers. The Assumptions chunk
   is where most of the editing happens; `simulate_one()` (or
   `simulate_trial()`) is the only function you are likely to rewrite.

3. Add a row to the index table above.


