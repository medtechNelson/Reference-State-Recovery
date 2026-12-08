# Shared model

RSR defines the reference state as the equilibrium of the person's healthy system:

```text
m₀ = −A⁻¹g
```

Here, `A` is the healthy dynamics matrix and `g` is the healthy forcing. After onset, the observed system is (`A′`, `g̃`), with equilibrium `mₐ = −A′⁻¹g̃`. One post-onset equilibrium does not determine the unobserved pair (`A`, `g`). The paper's three routes supply the missing information in different ways.

- [Route 1](../route-1/README.md) uses the person's repeated post-onset dynamics and an assumed drift law.
- [Route 2](../route-2/README.md) uses a qualifying cohort's pre-onset and post-onset changes.
- [Route 3](../route-3/README.md) uses constraints from records and laws specific to the person.

The route summaries are based on §§5–7 of the paper. The runnable simulations are under [src/](../src/README.md), and the formalized structural claims are under [lean/](../lean/README.md). The Lean model does not implement the clinical evidence channels or Monte Carlo experiments.
