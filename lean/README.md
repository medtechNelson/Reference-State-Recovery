# Lean formal model

This subproject uses Lean 4 and Mathlib to machine-check a small mathematical
core shared by the three route demonstrations:

- Route 1: a quadratic drift model equals the healthy dynamics and forcing at
  onset because its time basis vanishes there.
- Route 2: the equilibrium perturbation identity, stated for linear operators
  on an arbitrary vector space.
- Route 3: intersecting a candidate set with evidence cannot enlarge it.

This is a formalization of structural identities, not a Lean rewrite of the
Python Monte Carlo simulations or an implementation of clinical evidence
channels.

## Build

Install Lean using the [official installation instructions](https://lean-lang.org/install/),
then run these commands from this directory:

```bash
lake update
lake build
```

The Lean toolchain is pinned in `lean-toolchain`, and Mathlib is pinned to the
matching `v4.36.0` release in `lakefile.lean`.
