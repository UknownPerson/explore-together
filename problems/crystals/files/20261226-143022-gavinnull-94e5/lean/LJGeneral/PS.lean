import LJGeneral.Compose

/-!
# The class of Pérez-Sánchez's Lemma 1

`H(x) = ∫ W(|ξ|) cos(x·ξ) dξ` with `W ≥ 0`, `∫_{ℝ³} W(|ξ|) dξ < ∞` (i.e. `∫ k² W < ∞`), and
`H(x) ≤ c V(s|x|)` for `x ≠ 0`. No integrability of `H` is assumed. Then the dual certificate
gives `−H(0)/(2c) ≤ E`.
-/

open MeasureTheory Set Real LJ
open scoped RealInnerProductSpace FourierTransform ComplexOrder NNReal

namespace LJG

theorem weak_duality_PS (W : ℝ → ℝ) (hW0 : ∀ k, 0 ≤ k → 0 ≤ W k)
    (hWi : Integrable (fun ξ : E3 => W ‖ξ‖)) (c s : ℝ) (hc : 0 < c) (hs : 0 < s)
    (hle : ∀ x : E3, x ≠ 0 → (∫ ξ, W ‖ξ‖ * cos ⟪x, ξ⟫) ≤ c * V (s * ‖x‖))
    (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (R τ : ℝ) (hR : 0 < R) (hτ : 0 ≤ τ)
    (hF : ∀ k : ℝ, 0 < k → 0 ≤ LJC.Fhat S R τ k) :
    0 ≤ (∫ ξ : E3, W ‖ξ‖) / c + (S.map fun s => s.2 * V s.1).sum
      + τ * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by
  set μ : Measure E3 := volume.withDensity (fun ξ : E3 => ENNReal.ofReal (W ‖ξ‖)) with hμ
  have : IsFiniteMeasure μ := isFiniteMeasure_withDensity_ofReal hWi.2
  set φ : E3 → E3 := fun ξ => (2 * π * s)⁻¹ • ξ with hφ
  have hφc : Continuous φ := by simp only [hφ]; fun_prop
  set ν : Measure E3 := (Real.toNNReal c⁻¹) • μ.map φ with hν
  have : IsFiniteMeasure (μ.map φ) := inferInstance
  have : IsFiniteMeasure ν := inferInstance
  have key : ∀ y : E3, bochner ν y = (∫ ξ, W ‖ξ‖ * cos ⟪s⁻¹ • y, ξ⟫) / c := by
    intro y
    rw [bochner, hν, integral_smul_nnreal_measure,
      integral_map hφc.aemeasurable (by fun_prop : Continuous fun ξ : E3 =>
        cos (2 * π * ⟪ξ, y⟫)).aestronglyMeasurable,
      hμ, integral_withDensity_eq_integral_toReal_smul₀
        (hWi.aemeasurable.ennreal_ofReal)
        (Filter.Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)]
    rw [NNReal.smul_def, Real.coe_toNNReal _ (inv_nonneg.2 hc.le), smul_eq_mul, div_eq_inv_mul]
    congr 1
    refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
    simp only [hφ, smul_eq_mul, ENNReal.toReal_ofReal (hW0 _ (norm_nonneg ξ))]
    congr 2
    rw [inner_smul_left, inner_smul_left, real_inner_comm]
    simp only [conj_trivial]
    field_simp
  have hle' : ∀ y : E3, y ≠ 0 → bochner ν y ≤ V ‖y‖ := by
    intro y hy
    rw [key, div_le_iff₀ hc]
    have h := hle (s⁻¹ • y) (smul_ne_zero (inv_ne_zero hs.ne') hy)
    rw [norm_smul, Real.norm_of_nonneg (inv_nonneg.2 hs.le), ← mul_assoc,
      mul_inv_cancel₀ hs.ne', one_mul] at h
    linarith
  have h := weak_duality_general ν hle' S hS R τ hR hτ hF
  rw [key] at h
  simpa using h

end LJG

#print axioms LJG.weak_duality_PS
