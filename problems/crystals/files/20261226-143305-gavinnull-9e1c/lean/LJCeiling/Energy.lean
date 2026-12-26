import LJCeiling.Scale

/-!
# The moments `A₆`, `A₁₂` of the certificate and the value `−λ A₆² / (2 A₁₂)`
-/

namespace LJC

def powSumQ (n : ℕ) : List (ℚ × ℚ) → ℚ
  | [] => 0
  | s :: l => s.2 / s.1 ^ n + powSumQ n l

/-- `Aₙ = Σ wᵢ rᵢ⁻ⁿ + τ R³⁻ⁿ/(n − 3)` with `R = 5`. -/
def A6Q : ℚ := powSumQ 6 shellsQ + tauQ / (3 * 5 ^ 3)
def A12Q : ℚ := powSumQ 12 shellsQ + tauQ / (9 * 5 ^ 9)

theorem A_pos : 0 < A6Q ∧ 0 < A12Q := by decide +kernel

/-- The ceiling: `−λ A₆²/(2 A₁₂) ≤ −8.878496067952`. -/
theorem ceiling_value : lamQ * A6Q ^ 2 / (2 * A12Q) ≥ 8878496067952 / 10 ^ 12 := by decide +kernel

/-- Control: the same inequality fails one unit further in the twelfth decimal. -/
theorem ceiling_control : ¬ lamQ * A6Q ^ 2 / (2 * A12Q) ≥ 8878496067953 / 10 ^ 12 := by
  decide +kernel

lemma powSum_cast (n : ℕ) (l : List (ℚ × ℚ)) : (powSumQ n l : ℝ) = powSum n (castL l) := by
  induction l with
  | nil => simp [powSumQ, powSum, castL]
  | cons s l ih =>
    simp only [powSumQ, powSum, castL, List.map_cons] at ih ⊢
    push_cast; rw [ih]

end LJC
