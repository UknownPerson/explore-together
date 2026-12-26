import LJ80.Stability

/-! Audit: the statement spelled out with Mathlib notions only. -/

open LJ LJ80

/-- Same theorem without any project definition. -/
theorem lennard_jones_stability_80 (N : ℕ) (x : Fin N → EuclideanSpace ℝ (Fin 3))
    (hx : Function.Injective x) :
    -(9.131675567 : ℝ) * N ≤
      ∑ i, ∑ j ∈ Finset.Ioi i, (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6) := by
  have h := lennardJones_energy_ge80 x hx
  norm_num [V] at h ⊢
  exact h

#print axioms lennard_jones_stability_80
