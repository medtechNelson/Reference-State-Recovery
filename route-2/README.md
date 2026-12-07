# Route 2 — one visit and a qualifying cohort

Route 2 uses one post-onset observation for the person and a cohort observed both before and after onset. Cohort members supply the distribution of disease-related changes that the person's one visit cannot reveal.

## Cohort requirements

Cohort members must have the same disease, population, variables, and scaling as the person, and must be observed on both sides of onset. The person's changes must be exchangeable with the cohort's changes. The paper also requires covariate, stage, and treatment matching where those factors affect the alteration. Selection rules are to be fixed before computing alterations; held-out checks test preserved structure and transfer between cohorts.

## Estimates and set

The paper gives two estimators: one centres the altered matrix and forcing on cohort changes; the other centres the residual and state change, with a shrinkage parameter balancing the person's dynamics against cohort information. Held-out cohort members select between these forms and the adapted state. Conformal bounds give a set-valued report when the exchangeability assumptions hold. The guarantee depends on the alteration spread and the smallest singular value of the centred matrix.

The code in this repository demonstrates the linear, alteration-centred case across seven simulated alteration settings. It does not implement the full set of cohort channels or validate them on patient data. See paper §6 and the root README for run instructions.
