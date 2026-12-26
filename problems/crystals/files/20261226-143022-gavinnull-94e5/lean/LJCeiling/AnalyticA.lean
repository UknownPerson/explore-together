import LJCeiling.Defs
import LJStability.Stability

/-!
# Axis integrals in `ℝ³`

Adapted from `LJ.rotate` and `LJ.radial_fourier` of H. Pérez-Sánchez
(lennard-jones-stability-lean, MIT licence).

* `rotateG`: `∫ G ‖x‖ ⟪e, x⟫ dx = ∫ G ‖x‖ (‖e‖ x₀) dx`.
* `shell_axis`: `∫ ψ(‖x‖) cos(a x₀/‖x‖) dx = 4π (sin a / a) ∫₀^∞ k² ψ(k) dk`
  (the uniform average over directions of `cos(a ⟨e₀, u⟩)` is `sin a / a`).
* `ball_axis`: `∫_{|x|<R} cos(K x₀) dx = 4π (sin KR − KR cos KR)/K³`.
-/

open MeasureTheory Set Real LJ
open scoped RealInnerProductSpace

namespace LJC

/-- Rotation to the first axis, for any integrand depending on `‖x‖` and `⟪e, x⟫`. -/
lemma rotateG (G : ℝ → ℝ → ℝ) (e : E3) :
    ∫ x : E3, G ‖x‖ ⟪e, x⟫ = ∫ x : E3, G ‖x‖ (‖e‖ * x 0) := by
  set f : E3 := ‖e‖ • EuclideanSpace.single 0 1 with hf
  have hn : ‖f‖ = ‖e‖ := by simp [hf, norm_smul]
  set T := Submodule.reflection (ℝ ∙ (f - e))ᗮ with hT
  have hTf : T f = e := Submodule.reflection_sub hn
  rw [← T.measurePreserving.integral_comp' (f := T.toHomeomorph.toMeasurableEquiv)
    (g := fun x : E3 => G ‖x‖ ⟪e, x⟫)]
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  have h1 : ⟪e, T x⟫ = ‖e‖ * x 0 := by
    conv_lhs => rw [← hTf]
    rw [T.inner_map_map, hf, inner_smul_left, EuclideanSpace.inner_single_left]
    simp
  have h2 : (T.toHomeomorph.toMeasurableEquiv) x = T x := rfl
  simp only [h2, T.norm_map, h1]

lemma slab_cos' {a : ℝ} (ha : a ≠ 0) {k : ℝ} (hk : 0 < k) :
    ∫ z, (Ioo (-k) k).indicator (fun z => cos (a * (z / k))) z = 2 * k * sin a / a := by
  have e : (fun z => cos (a * (z / k))) = fun z => cos (a / k * z) := by
    funext z; congr 1; field_simp
  rw [e, slab_cos (div_ne_zero ha hk.ne') hk]
  field_simp

lemma meas_dir (a : ℝ) : Measurable fun ξ : E3 => cos (a * (ξ 0 / ‖ξ‖)) := by
  have h0 : Continuous fun ξ : E3 => ξ 0 := by fun_prop
  exact continuous_cos.measurable.comp
    (measurable_const.mul (h0.measurable.div continuous_norm.measurable))

/-- Average of `cos(a x₀/‖x‖)` against a radial weight. -/
theorem shell_axis (ψ : ℝ → ℝ) (hψ : Continuous ψ)
    (h1 : IntegrableOn (fun k => k * ψ k) (Ioi 0))
    (h2 : IntegrableOn (fun k => k ^ 2 * ψ k) (Ioi 0)) {a : ℝ} (ha : a ≠ 0) :
    ∫ ξ : E3, ψ ‖ξ‖ * cos (a * (ξ 0 / ‖ξ‖))
      = 4 * π * (sin a / a) * ∫ k in Ioi 0, k ^ 2 * ψ k := by
  let F : ℝ × E2 → ℝ := fun p =>
    ψ (√(p.1 ^ 2 + ‖p.2‖ ^ 2)) * cos (a * (p.1 / √(p.1 ^ 2 + ‖p.2‖ ^ 2)))
  have hF : ∀ ξ : E3, F (split ξ) = ψ ‖ξ‖ * cos (a * (ξ 0 / ‖ξ‖)) := fun ξ => by
    simp only [F, split_norm]; rfl
  have hWint : Integrable (fun ξ : E3 => ψ ‖ξ‖) := by
    rw [integrable_fun_norm_addHaar (volume : Measure E3)]
    simpa using h2
  have hI3 : Integrable (fun ξ : E3 => ψ ‖ξ‖ * cos (a * (ξ 0 / ‖ξ‖))) := by
    refine hWint.mul_bdd (c := 1) (meas_dir a).aestronglyMeasurable ?_
    exact Filter.Eventually.of_forall fun ξ => by simpa using abs_cos_le_one _
  have hFi : Integrable F (volume.prod volume) := by
    have := (split_preserving.integrable_comp_emb split.measurableEmbedding (g := F)).1
      (by simpa only [Function.comp_def, hF] using hI3)
    exact this
  have e1 : ∫ ξ : E3, ψ ‖ξ‖ * cos (a * (ξ 0 / ‖ξ‖)) = ∫ p, F p ∂(volume.prod volume) := by
    rw [← integral_congr_ae (Filter.Eventually.of_forall hF)]
    exact split_preserving.integral_comp' F
  rw [e1, integral_prod F hFi]
  let G : ℝ → ℝ → ℝ := fun z k =>
    (Ioo (-k) k).indicator (fun z => cos (a * (z / k))) z * (k * ψ k)
  have e2 : ∀ᵐ z : ℝ, ∫ w : E2, F (z, w) = 2 * π * ∫ k in Ioi 0, G z k := by
    have : ∀ᵐ z : ℝ, z ≠ 0 := by simp [ae_iff, measure_singleton]
    filter_upwards [this] with z hz
    have hz' : 0 < |z| := abs_pos.2 hz
    let W : ℝ → ℝ := fun s => ψ s * cos (a * (z / max s |z|))
    have hWc : Continuous W := by
      refine hψ.mul (continuous_cos.comp (continuous_const.mul
        (continuous_const.div (continuous_id.max continuous_const) fun s => ?_)))
      exact (lt_of_lt_of_le hz' (le_max_right s |z|)).ne'
    have hWi : IntegrableOn (fun k => k * W k) (Ioi 0) := by
      refine Integrable.mono' h1.norm ((by fun_prop : Continuous fun k => k * W k)
        |>.aestronglyMeasurable) (Filter.Eventually.of_forall fun k => ?_)
      simp only [W, norm_mul, Real.norm_eq_abs]
      have := abs_cos_le_one (a * (z / max k |z|))
      exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (abs_nonneg _) this) (abs_nonneg _)
    have hFW : ∀ w : E2, F (z, w) = W (√(z ^ 2 + ‖w‖ ^ 2)) := by
      intro w
      have hm : max (√(z ^ 2 + ‖w‖ ^ 2)) |z| = √(z ^ 2 + ‖w‖ ^ 2) :=
        max_eq_left (Real.abs_le_sqrt (by nlinarith [sq_nonneg ‖w‖]))
      simp only [F, W, hm]
    simp_rw [hFW]
    rw [plane_integral W hWc hWi hz]
    have : ∫ k in Ioi 0, G z k = ∫ k in Ioi |z|, k * W k := by
      rw [← integral_indicator measurableSet_Ioi, ← integral_indicator measurableSet_Ioi]
      congr 1; ext k
      by_cases hk : |z| < k
      · have h0 : 0 < k := (abs_nonneg z).trans_lt hk
        have hm : z ∈ Ioo (-k) k := abs_lt.1 hk
        have hmax : max k |z| = k := max_eq_left hk.le
        simp [G, W, hk, h0, hm, hmax]
        ring
      · have hm : z ∉ Ioo (-k) k := fun h => hk (abs_lt.2 h)
        have h0 : G z k = 0 := by simp only [G, indicator_of_notMem hm, zero_mul]
        simp [h0, hk, indicator]
    rw [this]
  rw [integral_congr_ae e2, integral_const_mul]
  have hGi : Integrable (Function.uncurry G) (volume.prod (volume.restrict (Ioi 0))) := by
    have hmeas : AEStronglyMeasurable (Function.uncurry G)
        (volume.prod (volume.restrict (Ioi 0))) := by
      have hs : MeasurableSet {p : ℝ × ℝ | -p.2 < p.1 ∧ p.1 < p.2} :=
        (measurableSet_lt (measurable_snd.neg) measurable_fst).inter
          (measurableSet_lt measurable_fst measurable_snd)
      have : Function.uncurry G = {p : ℝ × ℝ | -p.2 < p.1 ∧ p.1 < p.2}.indicator
          (fun p => cos (a * (p.1 / p.2)) * (p.2 * ψ p.2)) := by
        ext ⟨z, k⟩
        by_cases h : -k < z ∧ z < k <;> simp [G, indicator, h]
      rw [this]
      have hm : Measurable fun p : ℝ × ℝ => cos (a * (p.1 / p.2)) * (p.2 * ψ p.2) :=
        (continuous_cos.measurable.comp (measurable_const.mul
          (measurable_fst.div measurable_snd))).mul
          ((by fun_prop : Continuous fun p : ℝ × ℝ => p.2 * ψ p.2).measurable)
      exact (hm.indicator hs).aestronglyMeasurable
    rw [integrable_prod_iff' hmeas]
    have hb : ∀ k : ℝ, Integrable (fun z => (Ioo (-k) k).indicator
        (fun z => cos (a * (z / k))) z) := by
      intro k
      rw [integrable_indicator_iff measurableSet_Ioo]
      exact ((by fun_prop : Continuous fun z => cos (a * (z / k))).integrableOn_Icc).mono_set
        Ioo_subset_Icc_self
    refine ⟨Filter.Eventually.of_forall fun k => (hb k).mul_const (k * ψ k), ?_⟩
    refine Integrable.mono' (g := fun k => 2 * ‖k ^ 2 * ψ k‖) (h2.norm.const_mul 2)
      hmeas.norm.prod_swap.integral_prod_right' ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with k hk
    have hk : 0 < k := hk
    have hle : ∫ z, ‖(Ioo (-k) k).indicator (fun z => cos (a * (z / k))) z‖ ≤ 2 * k := by
      calc _ ≤ ∫ z, (Ioo (-k) k).indicator (fun _ => (1:ℝ)) z := by
            refine integral_mono (hb k).norm ?_ fun z => ?_
            · exact (integrable_indicator_iff measurableSet_Ioo).2 (by simp)
            · by_cases h : z ∈ Ioo (-k) k <;> simp [indicator, h, abs_cos_le_one]
        _ = 2 * k := by
            rw [integral_indicator measurableSet_Ioo]; simp [hk.le]; ring
    have hn : (0:ℝ) ≤ ∫ z, ‖(Ioo (-k) k).indicator (fun z => cos (a * (z / k))) z‖ :=
      integral_nonneg fun _ => norm_nonneg _
    simp only [Function.uncurry, G, norm_mul, integral_mul_const]
    have hkn : ‖k‖ = k := Real.norm_of_nonneg hk.le
    simp only [norm_norm, norm_pow, hkn, Real.norm_of_nonneg hn]
    nlinarith [mul_le_mul_of_nonneg_right hle (mul_nonneg hk.le (norm_nonneg (ψ k)))]
  rw [integral_integral_swap hGi, ← integral_const_mul, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioi fun k hk => ?_
  simp only [G]
  rw [integral_mul_const, slab_cos' ha hk]
  field_simp; ring

/-- `∫ ψ(‖x‖) dx = 4π ∫₀^∞ k² ψ(k) dk`. -/
lemma radial_total (ψ : ℝ → ℝ) : ∫ x : E3, ψ ‖x‖ = 4 * π * ∫ k in Ioi 0, k ^ 2 * ψ k := by
  have h := integral_fun_norm_addHaar (volume : Measure E3) ψ
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  rw [h, hb]
  simp only [finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul, nsmul_eq_mul]
  push_cast; ring

end LJC
