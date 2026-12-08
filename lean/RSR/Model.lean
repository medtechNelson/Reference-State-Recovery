module

import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Set.Basic
import Mathlib.Tactic.Abel

/-!
# Reference State Recovery: a small formal core

This file formalizes three structural claims used by the repository's route
demonstrations. It does not formalize their Monte Carlo implementations or any
clinical evidence assumptions.
-/

namespace ReferenceStateRecovery

section Route1

variable {K V : Type*} [Field K] [AddCommGroup V] [Module K V]

/-- A two-direction quadratic drift model for the observed dynamics. -/
def quadraticDynamicsDrift (A G₁ G₂ : V →ₗ[K] V) (s : K) : V →ₗ[K] V :=
  A + s • G₁ + s ^ 2 • G₂

/-- Because both drift basis functions vanish at onset, the dynamics there are healthy. -/
theorem quadratic_drift_at_onset (A G₁ G₂ : V →ₗ[K] V) :
    quadraticDynamicsDrift A G₁ G₂ 0 = A := by
  simp [quadraticDynamicsDrift]

/-- A matching quadratic drift model for the forcing vector. -/
def quadraticForcingDrift (g h₁ h₂ : V) (s : K) : V :=
  g + s • h₁ + s ^ 2 • h₂

/-- The forcing at onset is the healthy forcing. -/
theorem quadratic_forcing_at_onset (g h₁ h₂ : V) :
    quadraticForcingDrift (K := K) g h₁ h₂ (0 : K) = g := by
  simp [quadraticForcingDrift]

end Route1

section Route2

variable {K V : Type*} [Field K] [AddCommGroup V] [Module K V]

/--
The equilibrium perturbation identity in operator form. If `m₀` is the
equilibrium under `A` and `mₐ` is the equilibrium under `A + D`, applying `A`
to their difference gives `D mₐ`. This is the vector-space form of
`m₀ - mₐ = A⁻¹(D mₐ)` when `A` is invertible.
-/
theorem route2_equilibrium_identity
    (A D : V →ₗ[K] V) (g m₀ mₐ : V)
    (healthy_eq : A m₀ = -g)
    (altered_eq : (A + D) mₐ = -g) :
    A (m₀ - mₐ) = D mₐ := by
  calc
    A (m₀ - mₐ) = A m₀ - A mₐ := map_sub A m₀ mₐ
    _ = -g - A mₐ := by rw [healthy_eq]
    _ = D mₐ := by
      have altered_eq' : A mₐ + D mₐ = -g := by simpa using altered_eq
      calc
        -g - A mₐ = (A mₐ + D mₐ) - A mₐ := by rw [altered_eq'.symm]
        _ = D mₐ := by abel

end Route2

section Route3

variable {X : Type*}

/-- Filter a candidate reference set by one personal evidence channel. -/
def evidenceFilter (candidates : Set X) (evidence : X → Prop) : Set X :=
  {x | x ∈ candidates ∧ evidence x}

/-- Adding evidence can only shrink the candidate set. -/
theorem evidence_filter_is_subset (candidates : Set X) (evidence : X → Prop) :
    evidenceFilter candidates evidence ⊆ candidates := by
  intro x hx
  exact hx.1

/-- Adding another channel can only shrink the already-filtered set. -/
theorem adding_evidence_shrinks_again
    (candidates : Set X) (first second : X → Prop) :
    evidenceFilter (evidenceFilter candidates first) second ⊆
      evidenceFilter candidates first := by
  exact evidence_filter_is_subset _ _

end Route3

end ReferenceStateRecovery
