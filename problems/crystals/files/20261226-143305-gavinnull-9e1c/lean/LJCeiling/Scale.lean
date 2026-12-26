import LJCeiling.Main1
import LJStability.Stability

/-!
# Scaling the certificate and the exact value of the ceiling

The measure with weights `λ wᵢ`, radii `c rᵢ`, exterior radius `c R` and density `λ τ / c³`
has transform `1 + λ (Fhat (c k) − 1)`, which is `≥ 0` exactly when `Fhat (c k) ≥ 1 − 1/λ`.
Its energy is `λ (A₁₂ c⁻¹² − 2 A₆ c⁻⁶)`; at `c⁶ = A₁₂ / A₆` this is `−λ A₆² / A₁₂`.
-/

open Real

namespace LJC

noncomputable def scaleL (c lam : ℝ) (S : List (ℝ × ℝ)) : List (ℝ × ℝ) :=
  S.map fun s => (c * s.1, lam * s.2)

lemma shellSum_scale (c lam k : ℝ) (hc : c ≠ 0) (S : List (ℝ × ℝ)) :
    shellSum k (scaleL c lam S) = lam * shellSum (c * k) S := by
  induction S with
  | nil => simp [scaleL, shellSum]
  | cons s l ih =>
    simp only [scaleL, List.map_cons, shellSum] at ih ⊢
    rw [ih]
    have : k * (c * s.1) = c * k * s.1 := by ring
    rw [this]; ring

lemma ballFT_scale (c R k : ℝ) (hc : c ≠ 0) :
    ballFT (c * R) k / c ^ 3 = ballFT R (c * k) := by
  unfold ballFT
  have h1 : k * (c * R) = c * k * R := by ring
  rw [h1]
  field_simp

lemma Fhat_scale (c lam R τ k : ℝ) (hc : c ≠ 0) (S : List (ℝ × ℝ)) :
    Fhat (scaleL c lam S) (c * R) (lam * τ / c ^ 3) k = 1 + lam * (Fhat S R τ (c * k) - 1) := by
  unfold Fhat
  rw [shellSum_scale c lam k hc, ← ballFT_scale c R k hc]
  field_simp
  ring

/-- `Σ wᵢ rᵢ⁻ⁿ` -/
noncomputable def powSum (n : ℕ) : List (ℝ × ℝ) → ℝ
  | [] => 0
  | s :: l => s.2 / s.1 ^ n + powSum n l

lemma energy_scale (c lam : ℝ) (hc : c ≠ 0) (S : List (ℝ × ℝ)) :
    ((scaleL c lam S).map fun s => s.2 * LJ.V s.1).sum
      = lam * (powSum 12 S / c ^ 12 - 2 * (powSum 6 S / c ^ 6)) := by
  induction S with
  | nil => simp [scaleL, powSum]
  | cons s l ih =>
    simp only [scaleL, List.map_cons, List.sum_cons, powSum] at ih ⊢
    rw [ih]
    unfold LJ.V
    by_cases hs : s.1 = 0
    · simp [hs]
    · field_simp; ring

end LJC
