import LJCeiling.AnalyticA

/-!
# The ball and the exterior of the ball

* `ball_axis`: `∫_{|x|<R} cos(K x₀) dx = 4π ballFT R K` (slices are discs of area `π(R²−z²)`).
* `exterior_V`: `∫_{|x|≥R} V(|x|) dx = 4π (R⁻⁹/9 − 2R⁻³/3)`, with integrability.
-/

open MeasureTheory Set Real LJ
open scoped RealInnerProductSpace

namespace LJC

lemma disc_area {ρ : ℝ} (hρ : 0 ≤ ρ) :
    (volume : Measure E2).real (Metric.ball 0 ρ) = π * ρ ^ 2 := by
  simp only [Measure.real, EuclideanSpace.volume_ball_fin_two]
  rw [ENNReal.toReal_mul, ENNReal.toReal_pow, ENNReal.toReal_ofReal hρ,
    ENNReal.toReal_ofReal pi_pos.le]
  ring

lemma ballFT_integral (R : ℝ) {K : ℝ} (hK : K ≠ 0) :
    ∫ z in (-R)..R, π * (R ^ 2 - z ^ 2) * cos (K * z) = 4 * π * ballFT R K := by
  have hd : ∀ x ∈ uIcc (-R) R, HasDerivAt
      (fun u => π * ((R ^ 2 - u ^ 2) * sin (K * u) / K - 2 * u * cos (K * u) / K ^ 2
        + 2 * sin (K * u) / K ^ 3)) (π * (R ^ 2 - x ^ 2) * cos (K * x)) x := by
    intro x _
    have h1 : HasDerivAt (fun u => sin (K * u)) (cos (K * x) * K) x := by
      simpa using ((hasDerivAt_id x).const_mul K).sin
    have h2 : HasDerivAt (fun u => cos (K * u)) (-sin (K * x) * K) x := by
      simpa using ((hasDerivAt_id x).const_mul K).cos
    have h3 : HasDerivAt (fun u : ℝ => R ^ 2 - u ^ 2) (-(2 * x)) x := by
      simpa using ((hasDerivAt_pow 2 x).const_sub (R ^ 2))
    have h4 : HasDerivAt (fun u : ℝ => 2 * u) 2 x := by
      simpa using (hasDerivAt_id x).const_mul (2:ℝ)
    have := ((((h3.mul h1).div_const K).sub ((h4.mul h2).div_const (K ^ 2))).add
      ((h1.const_mul 2).div_const (K ^ 3))).const_mul π
    convert this using 1
    field_simp
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd
    ((by fun_prop : Continuous fun z : ℝ => π * (R ^ 2 - z ^ 2) * cos (K * z)).intervalIntegrable _ _)]
  unfold ballFT
  simp only [mul_neg, sin_neg, cos_neg]
  field_simp
  ring

theorem ball_axis {R K : ℝ} (hR : 0 < R) (hK : K ≠ 0) :
    ∫ x : E3, (if ‖x‖ < R then cos (K * x 0) else 0) = 4 * π * ballFT R K := by
  let F : ℝ × E2 → ℝ := fun p => if √(p.1 ^ 2 + ‖p.2‖ ^ 2) < R then cos (K * p.1) else 0
  have hF : ∀ ξ : E3, F (split ξ) = if ‖ξ‖ < R then cos (K * ξ 0) else 0 := fun ξ => by
    simp only [F, split_norm]; rfl
  have hind : (fun x : E3 => if ‖x‖ < R then cos (K * x 0) else 0)
      = (Metric.ball (0:E3) R).indicator (fun x => cos (K * x 0)) := by
    funext x; simp [indicator, mem_ball_zero_iff]
  have hI3 : Integrable (fun x : E3 => if ‖x‖ < R then cos (K * x 0) else 0) := by
    rw [hind, integrable_indicator_iff Metric.isOpen_ball.measurableSet]
    exact (ContinuousOn.integrableOn_compact (isCompact_closedBall 0 R)
      (by fun_prop : Continuous fun x : E3 => cos (K * x 0)).continuousOn).mono_set
      Metric.ball_subset_closedBall
  have hFi : Integrable F (volume.prod volume) := by
    have := (split_preserving.integrable_comp_emb split.measurableEmbedding (g := F)).1
      (by simpa only [Function.comp_def, hF] using hI3)
    exact this
  have e1 : ∫ x : E3, (if ‖x‖ < R then cos (K * x 0) else 0)
      = ∫ p, F p ∂(volume.prod volume) := by
    rw [← integral_congr_ae (Filter.Eventually.of_forall hF)]
    exact split_preserving.integral_comp' F
  rw [e1, integral_prod F hFi]
  have e2 : ∀ z : ℝ, ∫ w : E2, F (z, w)
      = (Ioo (-R) R).indicator (fun z => π * (R ^ 2 - z ^ 2) * cos (K * z)) z := by
    intro z
    by_cases hz : z ∈ Ioo (-R) R
    · have hz2 : z ^ 2 < R ^ 2 := by
        rw [← sq_abs]; exact pow_lt_pow_left₀ (abs_lt.2 hz) (abs_nonneg z) two_ne_zero
      have hρ : 0 ≤ R ^ 2 - z ^ 2 := by linarith
      have hFw : (fun w : E2 => F (z, w))
          = (Metric.ball (0:E2) √(R ^ 2 - z ^ 2)).indicator (fun _ => cos (K * z)) := by
        funext w
        have hiff : √(z ^ 2 + ‖w‖ ^ 2) < R ↔ ‖w‖ < √(R ^ 2 - z ^ 2) := by
          rw [Real.sqrt_lt' hR, Real.lt_sqrt (norm_nonneg w)]
          constructor <;> intro h <;> linarith
        by_cases h : ‖w‖ < √(R ^ 2 - z ^ 2)
        · simp [F, indicator, mem_ball_zero_iff, h, hiff.2 h]
        · have h' : ¬ √(z ^ 2 + ‖w‖ ^ 2) < R := fun h'' => h (hiff.1 h'')
          simp [F, indicator, mem_ball_zero_iff, h, h']
      rw [hFw, integral_indicator_const _ Metric.isOpen_ball.measurableSet,
        disc_area (Real.sqrt_nonneg _), Real.sq_sqrt hρ, indicator_of_mem hz, smul_eq_mul]
      try ring
    · rw [indicator_of_notMem hz]
      have h0 : ∀ w : E2, F (z, w) = 0 := by
        intro w
        have : ¬ √(z ^ 2 + ‖w‖ ^ 2) < R := by
          intro h
          apply hz
          have h1 : |z| ≤ √(z ^ 2 + ‖w‖ ^ 2) := Real.abs_le_sqrt (by nlinarith [sq_nonneg ‖w‖])
          exact abs_lt.1 (h1.trans_lt h)
        simp [F, this]
      simp [h0]
  simp_rw [e2]
  rw [integral_indicator measurableSet_Ioo, ← integral_Ioc_eq_integral_Ioo,
    ← intervalIntegral.integral_of_le (by linarith), ballFT_integral R hK]

/-! ## Exterior -/

lemma sq_mul_V {s : ℝ} (hs : 0 < s) :
    s ^ 2 * V s = s ^ (-10 : ℝ) - 2 * s ^ (-4 : ℝ) := by
  rw [Real.rpow_neg hs.le, Real.rpow_neg hs.le,
    show (10 : ℝ) = ((10 : ℕ) : ℝ) by norm_num, show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num,
    Real.rpow_natCast, Real.rpow_natCast]
  unfold V
  field_simp
  try ring

lemma ext_profile {R : ℝ} (hR : 0 < R) :
    IntegrableOn (fun s : ℝ => s ^ 2 * V s) (Ioi R) ∧
    ∫ s in Ioi R, s ^ 2 * V s = 1 / (9 * R ^ 9) - 2 / (3 * R ^ 3) := by
  have i10 := integrableOn_Ioi_rpow_of_lt (show (-10 : ℝ) < -1 by norm_num) hR
  have i4 := integrableOn_Ioi_rpow_of_lt (show (-4 : ℝ) < -1 by norm_num) hR
  have hcongr : EqOn (fun s : ℝ => s ^ 2 * V s)
      (fun s : ℝ => s ^ (-10 : ℝ) - 2 * s ^ (-4 : ℝ)) (Ioi R) :=
    fun s hs => sq_mul_V (hR.trans hs)
  have hint : IntegrableOn (fun s : ℝ => s ^ (-10 : ℝ) - 2 * s ^ (-4 : ℝ)) (Ioi R) :=
    i10.sub (i4.const_mul 2)
  refine ⟨hint.congr_fun hcongr.symm measurableSet_Ioi, ?_⟩
  rw [setIntegral_congr_fun measurableSet_Ioi hcongr, integral_sub i10 (i4.const_mul 2),
    integral_const_mul, integral_Ioi_rpow_of_lt (by norm_num) hR,
    integral_Ioi_rpow_of_lt (by norm_num) hR]
  norm_num
  field_simp
  try ring

theorem exterior_V {R : ℝ} (hR : 0 < R) :
    IntegrableOn (fun x : E3 => V ‖x‖) (Metric.ball (0:E3) R)ᶜ ∧
    ∫ x in (Metric.ball (0:E3) R)ᶜ, V ‖x‖ = 4 * π * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by
  set φ : ℝ → ℝ := fun s => if R ≤ s then V s else 0 with hφ
  have hind : (Metric.ball (0:E3) R)ᶜ.indicator (fun x : E3 => V ‖x‖) = fun x => φ ‖x‖ := by
    funext x; simp [indicator, mem_ball_zero_iff, hφ, not_lt]
  obtain ⟨hpi, hpv⟩ := ext_profile hR
  have hsub : ∀ s ∈ Ioi (0:ℝ), s ^ 2 * φ s = (Ici R).indicator (fun s => s ^ 2 * V s) s := by
    intro s _
    by_cases h : R ≤ s <;> simp [hφ, indicator, h]
  have hpi' : IntegrableOn (fun s : ℝ => s ^ 2 * φ s) (Ioi 0) := by
    refine IntegrableOn.congr_fun ?_ (fun s hs => (hsub s hs).symm) measurableSet_Ioi
    refine (integrable_indicator_iff measurableSet_Ici).2 ?_ |>.integrableOn
    exact (integrableOn_Ici_iff_integrableOn_Ioi).2 hpi
  have hval : ∫ s in Ioi (0:ℝ), s ^ 2 * φ s = ∫ s in Ioi R, s ^ 2 * V s := by
    rw [setIntegral_congr_fun measurableSet_Ioi hsub, setIntegral_indicator measurableSet_Ici,
      show Ioi (0:ℝ) ∩ Ici R = Ici R from inter_eq_right.2 (Ici_subset_Ioi.2 hR),
      integral_Ici_eq_integral_Ioi]
  constructor
  · rw [← integrable_indicator_iff Metric.isOpen_ball.measurableSet.compl, hind,
      integrable_fun_norm_addHaar (volume : Measure E3)]
    simpa using hpi'
  · rw [← integral_indicator Metric.isOpen_ball.measurableSet.compl, hind, radial_total, hval, hpv]

end LJC
