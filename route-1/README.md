# Route 1 — the person's own visits

Route 1 recovers the healthy system from repeated measurements of the same person after onset. It assumes that the dynamics matrix and forcing drift from their healthy values according to a low-rank time model:

```text
A′(s) = A + Σ φⱼ(s)Gⱼ
g̃(s) = g + Σ φⱼ(s)hⱼ
```

The post-onset visits provide `A′(sₖ)` and `g̃(sₖ)`. If the drift directions are low rank, combinations that annihilate every pair `(Gⱼ, hⱼ)` are preserved. Each such combination gives an exact equation for `m₀`.

## What anchors the drift

With a known onset date and growth law `φ(s)`, the visits can recover the healthy pair by extrapolating the dynamics and forcing to onset. With one recorded pre-onset component of `m₀`, the visits instead produce at most `p` candidates, where `p` is the number of state variables. Without either anchor, even two visits along a single drift direction leave a curve of candidate healthy systems.

The paper also gives a rank-`r` residual check for departures from the drift model and an error bound when the trajectory is only approximately linear. The assumptions are person-specific; no cohort is needed. This route is described in paper §5.

## Runnable demonstration

`python3 -m reference_state_recovery.route1` simulates noisy visits under a known quadratic drift basis and reports reference-state error for different visit counts. The onset time and basis are known in this toy setup; at least three visits are used to fit the intercept and two drift coefficients. It illustrates model-based extrapolation, not performance on clinical data. The default output is `results/route1_simulation_results.json`; use `--seed`, `--replicates`, or `--output PATH` to change the run.
