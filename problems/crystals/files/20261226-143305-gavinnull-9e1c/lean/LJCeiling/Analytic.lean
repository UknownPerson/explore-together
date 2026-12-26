import LJCeiling.AnalyticC

/-!
# Weak duality (main analytic statement)

If `H : ℝ³ → ℝ` is continuous and integrable, its Fourier transform is integrable, real and
nonnegative, and `H(x) ≤ V(|x|)` for `x ≠ 0`, then for every radial dual measure
`Σ wᵢ σ_{rᵢ} + (τ/4π) 1{|x|>R} dx` whose transform `Fhat` is nonnegative for `k > 0`,
`−H(0)/2 ≤ (Σ wᵢ V(rᵢ) + τ (R⁻⁹/9 − 2R⁻³/3))/2`.
-/

open MeasureTheory Set Real LJ
open scoped RealInnerProductSpace FourierTransform ComplexOrder

namespace LJC

theorem weak_duality (H : LJ.E3 → ℝ) (hc : Continuous H) (hi : MeasureTheory.Integrable H)
    (hFi : MeasureTheory.Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ)
    (hle : ∀ x : LJ.E3, x ≠ 0 → H x ≤ LJ.V ‖x‖)
    (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (R τ : ℝ) (hR : 0 < R) (hτ : 0 ≤ τ)
    (hF : ∀ k : ℝ, 0 < k → 0 ≤ Fhat S R τ k) :
    0 ≤ H 0 + (S.map fun s => s.2 * LJ.V s.1).sum + τ * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by
  set g : E3 → ℝ := fun ξ => (𝓕 (fun x => (H x : ℂ)) ξ).re with hgdef
  have hg : Integrable g := hFi.re
  have hg0 : ∀ ξ, 0 ≤ g ξ := fun ξ => (Complex.le_def.1 (hpos ξ)).1
  -- shells
  have hlist : ∀ l : List (ℝ × ℝ), (∀ s ∈ l, 0 < s.1 ∧ 0 ≤ s.2) →
      Integrable (fun ξ => g ξ * shellSum (2 * π * ‖ξ‖) l) ∧
      Zψ * ∫ ξ, g ξ * shellSum (2 * π * ‖ξ‖) l = (l.map fun s => s.2 * shellNum H s.1).sum := by
    intro l
    induction l with
    | nil => intro _; simp [shellSum]
    | cons s l ih =>
      intro hl
      obtain ⟨hr, _⟩ := hl s (by simp)
      obtain ⟨i1, e1⟩ := ih (fun t ht => hl t (by simp [ht]))
      obtain ⟨i2, e2⟩ := shell_pair hc hi hFi hpos hr
      have hfun : (fun ξ => g ξ * shellSum (2 * π * ‖ξ‖) (s :: l))
          = fun ξ => s.2 * (g ξ * (sin (2 * π * ‖ξ‖ * s.1) / (2 * π * ‖ξ‖ * s.1)))
            + g ξ * shellSum (2 * π * ‖ξ‖) l := by
        funext ξ; simp only [shellSum]; ring
      rw [hfun]
      refine ⟨(i2.const_mul _).add i1, ?_⟩
      rw [integral_add (i2.const_mul _) i1, integral_const_mul, List.map_cons, List.sum_cons,
        ← e1, e2]
      ring
  have hlistV : ∀ l : List (ℝ × ℝ), (∀ s ∈ l, 0 < s.1 ∧ 0 ≤ s.2) →
      (l.map fun s => s.2 * shellNum H s.1).sum ≤ Zψ * (l.map fun s => s.2 * V s.1).sum := by
    intro l
    induction l with
    | nil => intro _; simp
    | cons s l ih =>
      intro hl
      obtain ⟨hr, hw⟩ := hl s (by simp)
      have h1 := mul_le_mul_of_nonneg_left (shellNum_le hc hi hFi hpos hr hle) hw
      have h2 := ih (fun t ht => hl t (by simp [ht]))
      simp only [List.map_cons, List.sum_cons]
      nlinarith [h1, h2]
  obtain ⟨iS, eS⟩ := hlist S hS
  have hSV := hlistV S hS
  -- the origin
  have hH0 : H 0 = ∫ ξ, g ξ := by
    rw [fourier_rep hc hi hFi hpos 0]
    simp [hgdef]
  -- the ball and its exterior
  obtain ⟨iB, eB⟩ := ball_pair hc hi hFi hpos hR
  obtain ⟨iV, eV⟩ := exterior_V hR
  have hcompl := integral_add_compl (μ := volume) Metric.isOpen_ball.measurableSet hi
    (s := Metric.ball (0:E3) R)
  have hmono : ∫ x in (Metric.ball (0:E3) R)ᶜ, H x ≤ ∫ x in (Metric.ball (0:E3) R)ᶜ, V ‖x‖ := by
    refine setIntegral_mono_on hi.integrableOn iV Metric.isOpen_ball.measurableSet.compl
      fun x hx => hle x ?_
    rintro rfl
    exact hx (Metric.mem_ball_self hR)
  have hHint := integral_nonneg_of_fourier hi hpos
  set E := 1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)
  set Gb := ∫ ξ, g ξ * ballFT R (2 * π * ‖ξ‖)
  have hGb : -E ≤ Gb := by
    have h4 : -(4 * π * E) ≤ 4 * π * Gb := by rw [← eB, ← eV]; linarith
    have hp : (0:ℝ) < 4 * π := by positivity
    nlinarith
  -- positivity of the pairing
  have hA : 0 ≤ ∫ ξ, g ξ * Fhat S R τ (2 * π * ‖ξ‖) := by
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with ξ hξ
    have := norm_pos_iff.2 hξ
    exact mul_nonneg (hg0 ξ) (hF _ (by positivity))
  have hsplit : (fun ξ => g ξ * Fhat S R τ (2 * π * ‖ξ‖))
      = fun ξ => (g ξ + g ξ * shellSum (2 * π * ‖ξ‖) S) - τ * (g ξ * ballFT R (2 * π * ‖ξ‖)) := by
    funext ξ; unfold Fhat; ring
  have iB' : Integrable (fun ξ => τ * (g ξ * ballFT R (2 * π * ‖ξ‖))) := iB.const_mul τ
  have iGS : Integrable (fun ξ => g ξ + g ξ * shellSum (2 * π * ‖ξ‖) S) := hg.add iS
  rw [hsplit, integral_sub iGS iB', integral_add hg iS, integral_const_mul] at hA
  have hZ := Zψ_pos
  have k1 : -(τ * Zψ * Gb) ≤ τ * Zψ * E := by
    have := mul_le_mul_of_nonneg_left hGb (mul_nonneg hτ hZ.le)
    linarith
  have hZA := mul_nonneg hZ.le hA
  have key : 0 ≤ Zψ * (H 0 + (S.map fun s => s.2 * V s.1).sum + τ * E) := by
    have e1 : Zψ * ((∫ ξ, g ξ) + (∫ ξ, g ξ * shellSum (2 * π * ‖ξ‖) S) - τ * Gb)
        = Zψ * H 0 + (S.map fun s => s.2 * shellNum H s.1).sum - τ * Zψ * Gb := by
      rw [← eS, hH0]; ring
    rw [e1] at hZA
    nlinarith
  exact nonneg_of_mul_nonneg_right key hZ

#print axioms weak_duality

end LJC
