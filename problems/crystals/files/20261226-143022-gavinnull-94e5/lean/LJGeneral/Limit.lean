import LJGeneral.Damp

/-!
# From the restricted pairing inequality to every Bochner-form `H`

Apply the restricted pairing to `damp ν ε`, bound it using `H ≤ V` on the support of the dual
measure, and let `ε = 1/(n+1) → 0` (dominated convergence on `|x| > R`).
No integrability of `H` is used.
-/

open MeasureTheory Real Filter Topology
open scoped RealInnerProductSpace FourierTransform ComplexOrder

namespace LJG

open LJ

lemma ae_ne_zero' : ∀ᵐ x : E3, x ≠ 0 := by
  simp [ae_iff, measure_singleton]

/-- The radial weight s ↦ e^{−s}. -/
noncomputable def ex (s : ℝ) : ℝ := rexp (-s)

lemma ex_int : Integrable (fun x : E3 => ex ‖x‖) := by
  rw [integrable_fun_norm_addHaar (volume : Measure E3)]
  simpa [ex] using int_pow_exp 2

lemma expn_int : Integrable (fun x : E3 => rexp (-‖x‖)) := ex_int

lemma Zw_pos : 0 < Zw := by
  unfold Zw
  rw [integral_pos_iff_support_of_nonneg (fun x => (exp_pos _).le) expn_int]
  have : Function.support (fun x : E3 => rexp (-‖x‖)) = Set.univ := by
    ext x; simp [(exp_pos _).ne']
  rw [this]
  exact Measure.measure_univ_pos.2 (NeZero.ne _)

lemma norm_shell {r : ℝ} (hr : 0 < r) {x : E3} (hx : x ≠ 0) : ‖r • (‖x‖⁻¹ • x)‖ = r := by
  rw [norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.2 hx),
    Real.norm_of_nonneg hr.le, mul_one]

section

variable (ν : Measure E3) [IsFiniteMeasure ν]

omit [IsFiniteMeasure ν] in
lemma shellNum_damp (ε : ℝ) {r : ℝ} (hr : 0 < r) :
    shellNum (damp ν ε) r = rexp (-ε * r ^ 2) * shellNum (bochner ν) r := by
  unfold shellNum
  rw [← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [ae_ne_zero'] with x hx
  simp only [damp, norm_shell hr hx]
  ring

lemma shellNum_bochner_le (hle : ∀ x : E3, x ≠ 0 → bochner ν x ≤ V ‖x‖) {r : ℝ} (hr : 0 < r) :
    shellNum (bochner ν) r ≤ Zw * V r := by
  have hmeas : Measurable fun x : E3 => bochner ν (r • (‖x‖⁻¹ • x)) :=
    (bochner_continuous ν).measurable.comp (by fun_prop : Measurable fun x : E3 => r • (‖x‖⁻¹ • x))
  have hint : Integrable (fun x : E3 => rexp (-‖x‖) * bochner ν (r • (‖x‖⁻¹ • x))) :=
    expn_int.mul_bdd (c := ν.real Set.univ) hmeas.aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => by
        rw [Real.norm_eq_abs]; exact abs_bochner_le ν _)
  unfold shellNum Zw
  rw [← integral_mul_const]
  refine integral_mono_ae hint (expn_int.mul_const _) ?_
  filter_upwards [ae_ne_zero'] with x hx
  have hn := norm_shell hr hx
  have hne : r • (‖x‖⁻¹ • x) ≠ 0 := by
    intro h; rw [h, norm_zero] at hn; exact hr.ne' hn.symm
  have := hle _ hne
  rw [hn] at this
  exact mul_le_mul_of_nonneg_left this (exp_pos _).le

end

lemma list_tendsto (S : List (ℝ × ℝ)) {u : ℕ → ℝ → ℝ} {v : ℝ → ℝ}
    (h : ∀ s ∈ S, Tendsto (fun n => u n s.1) atTop (𝓝 (v s.1))) :
    Tendsto (fun n => (S.map fun s => s.2 * u n s.1).sum) atTop
      (𝓝 (S.map fun s => s.2 * v s.1).sum) := by
  induction S with
  | nil => simp
  | cons s l ih =>
    simp only [List.map_cons, List.sum_cons]
    exact ((h s (by simp)).const_mul s.2).add (ih fun t ht => h t (by simp [ht]))

/-- **General weak duality, modulo the restricted pairing.** If the pairing inequality holds for
the restricted class, then for every finite measure `ν` with `H = bochner ν ≤ V` off the origin,
`0 ≤ H(0) + Σ wᵢ V(rᵢ) + (τ/4π) ∫_{|x|>R} V`. -/
theorem general_of_pairing {S : List (ℝ × ℝ)} {R τ : ℝ} (hP : RestrictedPairing S R τ)
    (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (hR : 0 < R) (hτ : 0 ≤ τ)
    (ν : Measure E3) [IsFiniteMeasure ν] (hle : ∀ x : E3, x ≠ 0 → bochner ν x ≤ V ‖x‖)
    (hV : IntegrableOn (fun x : E3 => V ‖x‖) (Metric.ball (0:E3) R)ᶜ) :
    0 ≤ bochner ν 0 + (S.map fun s => s.2 * V s.1).sum
      + τ / (4 * π) * ∫ x in (Metric.ball (0:E3) R)ᶜ, V ‖x‖ := by
  set B := (Metric.ball (0:E3) R)ᶜ with hB
  have hBm : MeasurableSet B := Metric.isOpen_ball.measurableSet.compl
  have hZ := Zw_pos
  set εs : ℕ → ℝ := fun n => 1 / ((n : ℝ) + 1) with hεs
  have hεpos : ∀ n, 0 < εs n := fun n => by simp only [hεs]; positivity
  have hεlim : Tendsto εs atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  set a : ℕ → ℝ := fun n => bochner ν 0
    + (S.map fun s => s.2 * (rexp (-εs n * s.1 ^ 2) * V s.1)).sum
    + τ / (4 * π) * ∫ x in B, V ‖x‖ * rexp (-εs n * ‖x‖ ^ 2) with ha
  -- integrability of the damped majorant on `B`
  have hVe : ∀ ε : ℝ, 0 ≤ ε → IntegrableOn (fun x : E3 => V ‖x‖ * rexp (-ε * ‖x‖ ^ 2)) B := by
    intro ε hε
    refine Integrable.mono' hV.norm
      (hV.aestronglyMeasurable.mul (by fun_prop : Continuous fun x : E3 =>
        rexp (-ε * ‖x‖ ^ 2)).aestronglyMeasurable) (Filter.Eventually.of_forall fun x => ?_)
    rw [norm_mul, Real.norm_of_nonneg (exp_pos _).le]
    refine mul_le_of_le_one_right (norm_nonneg _) (exp_le_one_iff.2 ?_)
    have : 0 ≤ ε * ‖x‖ ^ 2 := by positivity
    linarith
  -- each `a n` is nonnegative
  have hpos : ∀ n, 0 ≤ a n := by
    intro n
    have hε := hεpos n
    have h := hP (damp ν (εs n)) (damp_continuous ν _) (damp_integrable ν hε)
      (damp_fourier_integrable ν hε) (damp_fourier_nonneg ν hε)
    have h0 : damp ν (εs n) 0 = bochner ν 0 := by simp [damp]
    have hsh : (S.map fun s => s.2 * shellNum (damp ν (εs n)) s.1).sum
        ≤ Zw * (S.map fun s => s.2 * (rexp (-εs n * s.1 ^ 2) * V s.1)).sum := by
      rw [← List.sum_map_mul_left]
      refine List.sum_le_sum fun s hs => ?_
      obtain ⟨hr, hw⟩ := hS s hs
      rw [shellNum_damp ν _ hr]
      have h1 := shellNum_bochner_le ν hle hr
      have h2 := mul_le_mul_of_nonneg_left h1 (exp_pos (-εs n * s.1 ^ 2)).le
      have h3 := mul_le_mul_of_nonneg_left h2 hw
      nlinarith [h3]
    have hext : ∫ x in B, damp ν (εs n) x ≤ ∫ x in B, V ‖x‖ * rexp (-εs n * ‖x‖ ^ 2) := by
      refine setIntegral_mono_on (damp_integrable ν hε).integrableOn (hVe _ hε.le) hBm
        fun x hx => ?_
      have hx0 : x ≠ 0 := by
        rintro rfl; exact hx (Metric.mem_ball_self hR)
      exact mul_le_mul_of_nonneg_right (hle x hx0) (exp_pos _).le
    have hc : 0 ≤ Zw * τ / (4 * π) := by positivity
    have hext' := mul_le_mul_of_nonneg_left hext hc
    have hexp : Zw * a n = Zw * bochner ν 0
        + Zw * (S.map fun s => s.2 * (rexp (-εs n * s.1 ^ 2) * V s.1)).sum
        + Zw * τ / (4 * π) * ∫ x in B, V ‖x‖ * rexp (-εs n * ‖x‖ ^ 2) := by
      simp only [ha]; ring
    have key : 0 ≤ Zw * a n := by
      rw [h0, ← hB] at h
      rw [hexp]
      linarith [h, hsh, hext']
    exact (mul_nonneg_iff_of_pos_left hZ).1 key
  -- the limit
  have hlim1 : Tendsto (fun n => (S.map fun s => s.2 * (rexp (-εs n * s.1 ^ 2) * V s.1)).sum)
      atTop (𝓝 (S.map fun s => s.2 * V s.1).sum) := by
    refine list_tendsto S (u := fun n r => rexp (-εs n * r ^ 2) * V r) fun s _ => ?_
    have hc : Continuous fun t : ℝ => rexp (-t * s.1 ^ 2) * V s.1 := by fun_prop
    have := (hc.tendsto 0).comp hεlim
    simpa [Function.comp_def] using this
  have hlim2 : Tendsto (fun n => ∫ x in B, V ‖x‖ * rexp (-εs n * ‖x‖ ^ 2)) atTop
      (𝓝 (∫ x in B, V ‖x‖)) := by
    refine tendsto_integral_of_dominated_convergence (fun x => ‖V ‖x‖‖)
      (fun n => (hVe _ (hεpos n).le).aestronglyMeasurable) hV.norm
      (fun n => Filter.Eventually.of_forall fun x => ?_) (Filter.Eventually.of_forall fun x => ?_)
    · rw [norm_mul, Real.norm_of_nonneg (exp_pos _).le]
      refine mul_le_of_le_one_right (norm_nonneg _) (exp_le_one_iff.2 ?_)
      have : 0 ≤ εs n * ‖x‖ ^ 2 := by have := hεpos n; positivity
      linarith
    · have hc : Continuous fun t : ℝ => V ‖x‖ * rexp (-t * ‖x‖ ^ 2) := by fun_prop
      have := (hc.tendsto 0).comp hεlim
      simpa [Function.comp_def] using this
  have hlim : Tendsto a atTop (𝓝 (bochner ν 0 + (S.map fun s => s.2 * V s.1).sum
      + τ / (4 * π) * ∫ x in B, V ‖x‖)) :=
    (tendsto_const_nhds.add hlim1).add (hlim2.const_mul _)
  exact ge_of_tendsto' hlim hpos

end LJG
