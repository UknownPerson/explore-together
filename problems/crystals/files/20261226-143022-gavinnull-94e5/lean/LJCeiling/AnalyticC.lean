import LJCeiling.AnalyticB

/-!
# Weak duality for the two-point bound with a radial dual measure

For `H` continuous and integrable on `ℝ³` with integrable, real, nonnegative Fourier transform
`g = 𝓕 H`, `H(x) = ∫ g(ξ) cos(2π⟪ξ, x⟫) dξ`. Pairing `H` with
`δ₀ + Σ wᵢ σ_{rᵢ} − (τ/4π) 1_{|x|<R}` gives `∫ g(ξ) Fhat(2π‖ξ‖) dξ ≥ 0`.

The shell average `σ_r` is realised without sphere measures as
`f ↦ (∫ e^{−‖x‖} f(r x/‖x‖) dx) / (∫ e^{−‖x‖} dx)` (see `shell_axis`).
-/

open MeasureTheory Set Real LJ
open scoped RealInnerProductSpace FourierTransform ComplexOrder

namespace LJC

section

variable {H : E3 → ℝ}

/-- Real Fourier inversion for a nonnegative transform. -/
lemma fourier_rep (hc : Continuous H) (hi : Integrable H)
    (hFi : Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ) (x : E3) :
    H x = ∫ ξ, (𝓕 (fun x => (H x : ℂ)) ξ).re * cos (2 * π * ⟪ξ, x⟫) := by
  set f : E3 → ℂ := fun x => (H x : ℂ) with hf
  have hcf : Continuous f := by fun_prop
  have hif : Integrable f := hi.ofReal
  have hinv := congrFun (hcf.fourierInv_fourier_eq hif hFi) x
  rw [fourierInv_eq'] at hinv
  have him : ∀ ξ, (𝓕 f ξ).im = 0 := fun ξ => ((Complex.le_def.1 (hpos ξ)).2).symm
  have hint : Integrable (fun v : E3 => Complex.exp (↑(2 * π * ⟪v, x⟫) * Complex.I) • 𝓕 f v) := by
    refine Integrable.mono' hFi.norm ?_ (Filter.Eventually.of_forall fun v => ?_)
    · exact ((by fun_prop : Continuous fun v : E3 =>
        Complex.exp (↑(2 * π * ⟪v, x⟫) * Complex.I)).aestronglyMeasurable).smul
        hFi.aestronglyMeasurable
    · rw [norm_smul, Complex.norm_exp_ofReal_mul_I, one_mul]
  have h := congrArg Complex.re hinv
  simp only [hf, Complex.ofReal_re] at h
  rw [← h, ← RCLike.re_to_complex, ← integral_re hint]
  refine integral_congr_ae (Filter.Eventually.of_forall fun v => ?_)
  simp only [RCLike.re_to_complex, smul_eq_mul, Complex.mul_re, Complex.exp_ofReal_mul_I_re,
    Complex.exp_ofReal_mul_I_im, him v]
  ring

lemma integral_nonneg_of_fourier (hi : Integrable H)
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ) : 0 ≤ ∫ x, H x := by
  have h0 := (Complex.le_def.1 (hpos 0)).1
  rw [fourier_eq] at h0
  simp only [inner_zero_right, neg_zero, AddChar.map_zero_eq_one, one_smul] at h0
  rw [integral_complex_ofReal] at h0
  simpa using h0

end

lemma abs_sinc_le (a : ℝ) : |sin a / a| ≤ 1 := by
  rcases eq_or_ne a 0 with h | h
  · simp [h]
  · rw [abs_div, div_le_one (abs_pos.2 h)]; exact abs_sin_le_abs

/-- The radial weight `ψ(s) = e^{−s}`. -/
noncomputable def ψ (s : ℝ) : ℝ := exp (-s)

lemma ψ_cont : Continuous ψ := by unfold ψ; fun_prop
lemma ψ_nonneg (s : ℝ) : 0 ≤ ψ s := (exp_pos _).le
lemma ψ_i1 : IntegrableOn (fun k => k * ψ k) (Ioi 0) := by
  simpa [ψ] using int_pow_exp 1
lemma ψ_i2 : IntegrableOn (fun k => k ^ 2 * ψ k) (Ioi 0) := by
  simpa [ψ] using int_pow_exp 2
lemma ψ_int : Integrable (fun x : E3 => ψ ‖x‖) := by
  rw [integrable_fun_norm_addHaar (volume : Measure E3)]
  simpa using ψ_i2

/-- `Z = ∫ e^{−‖x‖} dx > 0`. -/
noncomputable def Zψ : ℝ := ∫ x : E3, ψ ‖x‖

lemma Zψ_pos : 0 < Zψ := by
  unfold Zψ
  rw [integral_pos_iff_support_of_nonneg (fun x => ψ_nonneg _) ψ_int]
  have : Function.support (fun x : E3 => ψ ‖x‖) = univ := by
    ext x; simp [ψ, (exp_pos _).ne']
  rw [this]
  exact Measure.measure_univ_pos.2 (NeZero.ne _)

lemma ae_ne_zero : ∀ᵐ x : E3, x ≠ 0 := by
  simp [ae_iff, measure_singleton]

/-- The shell average of a plane wave. -/
lemma shell_wave {ξ : E3} (hξ : ξ ≠ 0) {r : ℝ} (hr : 0 < r) :
    ∫ x : E3, ψ ‖x‖ * cos (2 * π * ⟪ξ, r • (‖x‖⁻¹ • x)⟫)
      = Zψ * (sin (2 * π * ‖ξ‖ * r) / (2 * π * ‖ξ‖ * r)) := by
  have ha : 2 * π * ‖ξ‖ * r ≠ 0 := by
    have := norm_pos_iff.2 hξ; positivity
  have e : (fun x : E3 => ψ ‖x‖ * cos (2 * π * ⟪ξ, r • (‖x‖⁻¹ • x)⟫))
      = fun x => ψ ‖x‖ * cos (2 * π * (r * (‖x‖⁻¹ * ⟪ξ, x⟫))) := by
    funext x; simp only [real_inner_smul_right]
  have hrot : ∫ x : E3, ψ ‖x‖ * cos (2 * π * (r * (‖x‖⁻¹ * ⟪ξ, x⟫)))
      = ∫ x : E3, ψ ‖x‖ * cos (2 * π * (r * (‖x‖⁻¹ * (‖ξ‖ * x 0)))) :=
    rotateG (fun s t => ψ s * cos (2 * π * (r * (s⁻¹ * t)))) ξ
  rw [e, hrot]
  have e2 : (fun x : E3 => ψ ‖x‖ * cos (2 * π * (r * (‖x‖⁻¹ * (‖ξ‖ * x 0)))))
      = fun x => ψ ‖x‖ * cos ((2 * π * ‖ξ‖ * r) * (x 0 / ‖x‖)) := by
    funext x; congr 2; ring
  rw [e2, shell_axis ψ ψ_cont ψ_i1 ψ_i2 ha, Zψ, radial_total]
  ring

/-- The ball integral of a plane wave. -/
lemma ball_wave {ξ : E3} (hξ : ξ ≠ 0) {R : ℝ} (hR : 0 < R) :
    ∫ x in Metric.ball (0:E3) R, cos (2 * π * ⟪ξ, x⟫) = 4 * π * ballFT R (2 * π * ‖ξ‖) := by
  have hK : 2 * π * ‖ξ‖ ≠ 0 := by have := norm_pos_iff.2 hξ; positivity
  rw [← integral_indicator Metric.isOpen_ball.measurableSet]
  have e : (Metric.ball (0:E3) R).indicator (fun x => cos (2 * π * ⟪ξ, x⟫))
      = fun x => if ‖x‖ < R then cos (2 * π * ⟪ξ, x⟫) else 0 := by
    funext x; simp [indicator, mem_ball_zero_iff]
  have hrot : ∫ x : E3, (if ‖x‖ < R then cos (2 * π * ⟪ξ, x⟫) else 0)
      = ∫ x : E3, (if ‖x‖ < R then cos (2 * π * (‖ξ‖ * x 0)) else 0) :=
    rotateG (fun s t => if s < R then cos (2 * π * t) else 0) ξ
  rw [e, hrot]
  have e2 : (fun x : E3 => if ‖x‖ < R then cos (2 * π * (‖ξ‖ * x 0)) else 0)
      = fun x => if ‖x‖ < R then cos ((2 * π * ‖ξ‖) * x 0) else 0 := by
    funext x; congr 2; ring
  rw [e2, ball_axis hR hK]

section

variable {H : E3 → ℝ} (hc : Continuous H) (hi : Integrable H)
    (hFi : Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ)
include hc hi hFi hpos

/-- Numerator of the shell average of `H` at radius `r`. -/
noncomputable def shellNum (H : E3 → ℝ) (r : ℝ) : ℝ := ∫ x : E3, ψ ‖x‖ * H (r • (‖x‖⁻¹ • x))

lemma H_bound (y : E3) : |H y| ≤ ∫ ξ, (𝓕 (fun x => (H x : ℂ)) ξ).re := by
  rw [fourier_rep hc hi hFi hpos y, ← Real.norm_eq_abs]
  refine norm_integral_le_of_norm_le hFi.re (Filter.Eventually.of_forall fun ξ => ?_)
  have h0 := (Complex.le_def.1 (hpos ξ)).1
  rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg h0]
  exact mul_le_of_le_one_right h0 (abs_cos_le_one _)

lemma shell_pair {r : ℝ} (hr : 0 < r) :
    Integrable (fun ξ : E3 => (𝓕 (fun x => (H x : ℂ)) ξ).re
        * (sin (2 * π * ‖ξ‖ * r) / (2 * π * ‖ξ‖ * r))) ∧
    shellNum H r = Zψ * ∫ ξ, (𝓕 (fun x => (H x : ℂ)) ξ).re
        * (sin (2 * π * ‖ξ‖ * r) / (2 * π * ‖ξ‖ * r)) := by
  set g : E3 → ℝ := fun ξ => (𝓕 (fun x => (H x : ℂ)) ξ).re with hgdef
  have hg : Integrable g := hFi.re
  have hg0 : ∀ ξ, 0 ≤ g ξ := fun ξ => (Complex.le_def.1 (hpos ξ)).1
  have hmeas_s : Measurable fun ξ : E3 => sin (2 * π * ‖ξ‖ * r) / (2 * π * ‖ξ‖ * r) := by
    have : Continuous fun ξ : E3 => 2 * π * ‖ξ‖ * r := by fun_prop
    exact (continuous_sin.comp this).measurable.div this.measurable
  refine ⟨hg.mul_bdd (c := 1) hmeas_s.aestronglyMeasurable
    (Filter.Eventually.of_forall fun ξ => by rw [Real.norm_eq_abs]; exact abs_sinc_le _), ?_⟩
  let f2 : E3 → E3 → ℝ := fun x ξ => ψ ‖x‖ * (g ξ * cos (2 * π * ⟪ξ, r • (‖x‖⁻¹ • x)⟫))
  have hf2 : Integrable (Function.uncurry f2) (volume.prod volume) := by
    refine Integrable.mono' (ψ_int.mul_prod hg) ?_ (Filter.Eventually.of_forall fun p => ?_)
    · have hm : Measurable fun p : E3 × E3 => cos (2 * π * ⟪p.2, r • (‖p.1‖⁻¹ • p.1)⟫) :=
        continuous_cos.measurable.comp (measurable_const.mul (measurable_snd.inner
          (by fun_prop : Measurable fun p : E3 × E3 => r • (‖p.1‖⁻¹ • p.1))))
      exact ((ψ_cont.comp continuous_norm).comp continuous_fst).aestronglyMeasurable.mul
        (hg.aestronglyMeasurable.comp_snd.mul hm.aestronglyMeasurable)
    · simp only [Function.uncurry, f2, norm_mul, Real.norm_eq_abs, abs_of_nonneg (ψ_nonneg _),
        abs_of_nonneg (hg0 _)]
      exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (hg0 _) (abs_cos_le_one _))
        (ψ_nonneg _)
  have e1 : shellNum H r = ∫ x, ∫ ξ, f2 x ξ := by
    unfold shellNum
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [f2]
    rw [integral_const_mul, fourier_rep hc hi hFi hpos]
  rw [e1, integral_integral_swap hf2, ← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [ae_ne_zero] with ξ hξ
  simp only [f2]
  have : ∀ x : E3, ψ ‖x‖ * (g ξ * cos (2 * π * ⟪ξ, r • (‖x‖⁻¹ • x)⟫))
      = g ξ * (ψ ‖x‖ * cos (2 * π * ⟪ξ, r • (‖x‖⁻¹ • x)⟫)) := fun x => by ring
  simp_rw [this]
  rw [integral_const_mul, shell_wave hξ hr]
  ring

lemma ball_pair {R : ℝ} (hR : 0 < R) :
    Integrable (fun ξ : E3 => (𝓕 (fun x => (H x : ℂ)) ξ).re * ballFT R (2 * π * ‖ξ‖)) ∧
    ∫ x in Metric.ball (0:E3) R, H x
      = 4 * π * ∫ ξ, (𝓕 (fun x => (H x : ℂ)) ξ).re * ballFT R (2 * π * ‖ξ‖) := by
  set g : E3 → ℝ := fun ξ => (𝓕 (fun x => (H x : ℂ)) ξ).re with hgdef
  have hg : Integrable g := hFi.re
  have hg0 : ∀ ξ, 0 ≤ g ξ := fun ξ => (Complex.le_def.1 (hpos ξ)).1
  set μ := (volume : Measure E3).restrict (Metric.ball 0 R)
  have : IsFiniteMeasure μ :=
    ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top (μ := volume)⟩
  let f3 : E3 → E3 → ℝ := fun x ξ => g ξ * cos (2 * π * ⟪ξ, x⟫)
  have hf3 : Integrable (Function.uncurry f3) (μ.prod volume) := by
    refine Integrable.mono' ((integrable_const (1:ℝ)).mul_prod hg) ?_
      (Filter.Eventually.of_forall fun p => ?_)
    · have hm : Measurable fun p : E3 × E3 => cos (2 * π * ⟪p.2, p.1⟫) :=
        continuous_cos.measurable.comp (measurable_const.mul (measurable_snd.inner measurable_fst))
      exact hg.aestronglyMeasurable.comp_snd.mul hm.aestronglyMeasurable
    · simp only [Function.uncurry, f3, norm_mul, Real.norm_eq_abs, abs_of_nonneg (hg0 _), one_mul]
      exact mul_le_of_le_one_right (hg0 _) (abs_cos_le_one _)
  have hint := hf3.integral_prod_right
  have hae : (fun ξ => ∫ x, f3 x ξ ∂μ) =ᵐ[volume]
      fun ξ => 4 * π * (g ξ * ballFT R (2 * π * ‖ξ‖)) := by
    filter_upwards [ae_ne_zero] with ξ hξ
    simp only [f3, μ]
    rw [integral_const_mul, ball_wave hξ hR]
    ring
  have hi2 : Integrable (fun ξ => g ξ * ballFT R (2 * π * ‖ξ‖)) := by
    have := (hint.congr hae).const_mul (1 / (4 * π))
    refine this.congr (Filter.Eventually.of_forall fun ξ => ?_)
    simp only; field_simp
  refine ⟨hi2, ?_⟩
  have e1 : ∫ x in Metric.ball (0:E3) R, H x = ∫ x, ∫ ξ, f3 x ξ ∂volume ∂μ := by
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [f3]
    rw [fourier_rep hc hi hFi hpos x]
  rw [e1, integral_integral_swap hf3, integral_congr_ae hae, integral_const_mul]

lemma shellNum_le {r : ℝ} (hr : 0 < r) (hle : ∀ x : E3, x ≠ 0 → H x ≤ V ‖x‖) :
    shellNum H r ≤ Zψ * V r := by
  set C := ∫ ξ, (𝓕 (fun x => (H x : ℂ)) ξ).re
  have hmeas : Measurable fun x : E3 => H (r • (‖x‖⁻¹ • x)) :=
    hc.measurable.comp (by fun_prop : Measurable fun x : E3 => r • (‖x‖⁻¹ • x))
  have hint : Integrable (fun x : E3 => ψ ‖x‖ * H (r • (‖x‖⁻¹ • x))) :=
    ψ_int.mul_bdd (c := C) hmeas.aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => by
        rw [Real.norm_eq_abs]; exact H_bound hc hi hFi hpos _)
  unfold shellNum Zψ
  rw [← integral_mul_const]
  refine integral_mono_ae hint (ψ_int.mul_const _) ?_
  filter_upwards [ae_ne_zero] with x hx
  have hn : ‖r • (‖x‖⁻¹ • x)‖ = r := by
    rw [norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.2 hx),
      Real.norm_of_nonneg hr.le, mul_one]
  have hne : r • (‖x‖⁻¹ • x) ≠ 0 := by
    intro h; rw [h, norm_zero] at hn; exact hr.ne' hn.symm
  have := hle _ hne
  rw [hn] at this
  exact mul_le_mul_of_nonneg_left this (ψ_nonneg _)

end

end LJC
