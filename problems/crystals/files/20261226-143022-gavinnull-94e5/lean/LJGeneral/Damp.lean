import LJGeneral.Defs

/-!
# Gaussian damping of a Bochner-form function

For a finite measure `ν` and `ε > 0`, `damp ν ε` is continuous and integrable, and its Fourier
transform is the real, nonnegative, integrable function `w ↦ ∫ kern ε w ξ dν(ξ)`.
So `damp ν ε` lies in the restricted class of `LJC.weak_duality`.
-/

open MeasureTheory Real GaussianFourier
open scoped RealInnerProductSpace FourierTransform ComplexOrder

namespace LJG

open LJ

section

variable (ν : Measure E3) [IsFiniteMeasure ν]

lemma bochner_continuous : Continuous (bochner ν) := by
  unfold bochner
  refine continuous_of_dominated (bound := fun _ => (1:ℝ)) (fun x => ?_) (fun x => ?_)
    (integrable_const 1) ?_
  · exact (by fun_prop : Continuous fun ξ : E3 => cos (2 * π * ⟪ξ, x⟫)).aestronglyMeasurable
  · exact Filter.Eventually.of_forall fun ξ => by
      simpa [Real.norm_eq_abs] using abs_cos_le_one _
  · exact Filter.Eventually.of_forall fun ξ => by fun_prop

lemma abs_bochner_le (x : E3) : |bochner ν x| ≤ ν.real Set.univ := by
  unfold bochner
  have := norm_integral_le_of_norm_le_const (μ := ν) (C := 1)
    (f := fun ξ : E3 => cos (2 * π * ⟪ξ, x⟫))
    (Filter.Eventually.of_forall fun ξ => by simpa [Real.norm_eq_abs] using abs_cos_le_one _)
  simpa [Real.norm_eq_abs] using this

end

lemma gaussR {ε : ℝ} (hε : 0 < ε) : Integrable (fun v : E3 => rexp (-ε * ‖v‖ ^ 2)) := by
  have h := integrable_cexp_neg_mul_sq_norm_add (V := E3) (b := (ε : ℂ)) (by simpa using hε) 0 0
  refine h.norm.congr (Filter.Eventually.of_forall fun v => ?_)
  simp only [inner_zero_left, Complex.ofReal_zero, mul_zero, add_zero]
  rw [show -(ε : ℂ) * (‖v‖ : ℂ) ^ 2 = ((-ε * ‖v‖ ^ 2 : ℝ) : ℂ) by push_cast; ring,
    Complex.norm_exp_ofReal]

/-- Fourier transform of `damp`, as a function of the frequency `w` and of `ξ ∈ supp ν`. -/
noncomputable def kern (ε : ℝ) (w ξ : E3) : ℝ :=
  (π / ε) ^ ((3:ℝ) / 2) * (rexp (-π ^ 2 * ‖ξ - w‖ ^ 2 / ε) + rexp (-π ^ 2 * ‖-ξ - w‖ ^ 2 / ε)) / 2

lemma kern_nonneg (ε : ℝ) (w ξ : E3) (hε : 0 < ε) : 0 ≤ kern ε w ξ := by
  unfold kern; positivity

lemma exp_key (a b b2 c : ℂ) :
    Complex.exp a * ((Complex.exp b + Complex.exp b2) / 2 * Complex.exp c)
      = (Complex.exp (c + b + a) + Complex.exp (c + b2 + a)) / 2 := by
  simp only [Complex.exp_add]; ring

lemma pt (ε : ℝ) (v w ξ : E3) :
    Complex.exp (↑(-2 * π * ⟪v, w⟫) * Complex.I) •
        ((cos (2 * π * ⟪ξ, v⟫) * rexp (-ε * ‖v‖ ^ 2) : ℝ) : ℂ)
      = (Complex.exp (-(ε : ℂ) * (‖v‖ : ℂ) ^ 2 + (2 * π * Complex.I) * (⟪ξ - w, v⟫ : ℂ))
        + Complex.exp (-(ε : ℂ) * (‖v‖ : ℂ) ^ 2 + (2 * π * Complex.I) * (⟪-ξ - w, v⟫ : ℂ))) / 2 := by
  rw [smul_eq_mul, Complex.ofReal_mul (cos (2 * π * ⟪ξ, v⟫)), Complex.ofReal_cos, Complex.ofReal_exp, Complex.cos, exp_key]
  simp only [inner_sub_left, inner_neg_left, real_inner_comm v w]
  congr 1
  congr 1 <;> congr 1 <;> push_cast <;> ring

lemma gauss_int {ε : ℝ} (hε : 0 < ε) (u : E3) :
    ∫ v : E3, Complex.exp (-(ε : ℂ) * (‖v‖ : ℂ) ^ 2 + (2 * π * Complex.I) * (⟪u, v⟫ : ℂ))
      = (((π / ε) ^ ((3:ℝ) / 2) * rexp (-π ^ 2 * ‖u‖ ^ 2 / ε) : ℝ) : ℂ) := by
  rw [integral_cexp_neg_mul_sq_norm_add (by simpa using hε) (2 * π * Complex.I) u,
    finrank_euclideanSpace_fin, Complex.ofReal_mul,
    Complex.ofReal_cpow (by positivity), Complex.ofReal_exp]
  have hε' : (ε : ℂ) ≠ 0 := by exact_mod_cast hε.ne'
  congr 1
  · push_cast; ring_nf
  · congr 1
    push_cast
    rw [mul_pow, mul_pow, Complex.I_sq]
    field_simp
    ring

section

variable (ν : Measure E3) [IsFiniteMeasure ν]

lemma damp_continuous (ε : ℝ) : Continuous (damp ν ε) :=
  (bochner_continuous ν).mul (by fun_prop)

lemma damp_integrable {ε : ℝ} (hε : 0 < ε) : Integrable (damp ν ε) := by
  have h := (gaussR hε).mul_bdd (c := ν.real Set.univ)
    (bochner_continuous ν).aestronglyMeasurable
    (Filter.Eventually.of_forall fun x => by
      rw [Real.norm_eq_abs]; exact abs_bochner_le ν x)
  refine h.congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [damp]; ring

lemma damp_fourier {ε : ℝ} (hε : 0 < ε) (w : E3) :
    𝓕 (fun x => (damp ν ε x : ℂ)) w = ((∫ ξ, kern ε w ξ ∂ν : ℝ) : ℂ) := by
  set Φ : E3 → E3 → ℂ := fun v ξ => Complex.exp (↑(-2 * π * ⟪v, w⟫) * Complex.I) •
    ((cos (2 * π * ⟪ξ, v⟫) * rexp (-ε * ‖v‖ ^ 2) : ℝ) : ℂ) with hΦdef
  have hΦ : Integrable (Function.uncurry Φ) ((volume : Measure E3).prod ν) := by
    refine Integrable.mono' ((gaussR hε).mul_prod (integrable_const (1:ℝ)) (μ := volume) (ν := ν))
      ?_ (Filter.Eventually.of_forall fun p => ?_)
    · exact (by fun_prop : Continuous fun p : E3 × E3 =>
        Complex.exp (↑(-2 * π * ⟪p.1, w⟫) * Complex.I) •
          ((cos (2 * π * ⟪p.2, p.1⟫) * rexp (-ε * ‖p.1‖ ^ 2) : ℝ) : ℂ)).aestronglyMeasurable
    · simp only [Function.uncurry, hΦdef, norm_smul, Complex.norm_exp_ofReal_mul_I, one_mul,
        Complex.norm_real, Real.norm_eq_abs, abs_mul, abs_of_pos (exp_pos _), mul_one]
      exact mul_le_of_le_one_left (exp_pos _).le (abs_cos_le_one _)
  have step1 : ∀ v : E3, Complex.exp (↑(-2 * π * ⟪v, w⟫) * Complex.I) • ((damp ν ε v : ℝ) : ℂ)
      = ∫ ξ, Φ v ξ ∂ν := by
    intro v
    simp only [hΦdef, damp, bochner, smul_eq_mul]
    rw [← integral_mul_const, ← integral_complex_ofReal, ← integral_const_mul]
  rw [fourier_eq']
  simp_rw [step1]
  rw [integral_integral_swap hΦ, ← integral_complex_ofReal]
  refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
  simp only [hΦdef, pt]
  rw [integral_div, integral_add
    (integrable_cexp_neg_mul_sq_norm_add (by simpa using hε) _ _)
    (integrable_cexp_neg_mul_sq_norm_add (by simpa using hε) _ _),
    gauss_int hε, gauss_int hε]
  simp only [kern]
  push_cast
  ring

lemma damp_fourier_nonneg {ε : ℝ} (hε : 0 < ε) (w : E3) :
    0 ≤ 𝓕 (fun x => (damp ν ε x : ℂ)) w := by
  rw [damp_fourier ν hε]
  exact Complex.zero_le_real.2 (integral_nonneg fun ξ => kern_nonneg ε w ξ hε)

lemma kern_slice {ε : ℝ} (hε : 0 < ε) (ξ : E3) : Integrable (fun w => kern ε w ξ) := by
  have hg := gaussR (div_pos (pow_pos pi_pos 2) hε)
  have h1 : Integrable (fun w : E3 => rexp (-π ^ 2 * ‖ξ - w‖ ^ 2 / ε)) := by
    refine (hg.comp_sub_left ξ).congr (Filter.Eventually.of_forall fun w => ?_)
    simp only; congr 1; ring
  have h2 : Integrable (fun w : E3 => rexp (-π ^ 2 * ‖-ξ - w‖ ^ 2 / ε)) := by
    refine (hg.comp_sub_left (-ξ)).congr (Filter.Eventually.of_forall fun w => ?_)
    simp only; congr 1; ring
  exact ((h1.add h2).const_mul _).div_const _

lemma kern_slice_integral {ε : ℝ} (hε : 0 < ε) (ξ : E3) :
    ∫ w, kern ε w ξ = ∫ w, kern ε w 0 := by
  have h1 : ∀ a : E3, ∫ w : E3, rexp (-π ^ 2 * ‖a - w‖ ^ 2 / ε)
      = ∫ w : E3, rexp (-π ^ 2 * ‖w‖ ^ 2 / ε) := fun a =>
    integral_sub_left_eq_self (fun u : E3 => rexp (-π ^ 2 * ‖u‖ ^ 2 / ε)) volume a
  have hi : Integrable (fun w : E3 => rexp (-π ^ 2 * ‖w‖ ^ 2 / ε)) :=
    (gaussR (div_pos (pow_pos pi_pos 2) hε)).congr
      (Filter.Eventually.of_forall fun w => by simp only; congr 1; ring)
  have ia : ∀ a : E3, Integrable (fun w : E3 => rexp (-π ^ 2 * ‖a - w‖ ^ 2 / ε)) :=
    fun a => hi.comp_sub_left a
  simp only [kern]
  rw [integral_div, integral_div, integral_const_mul, integral_const_mul,
    integral_add (ia ξ) (ia (-ξ)), integral_add (ia 0) (ia (-0)), h1, h1, h1, h1]

lemma kern_prod_int {ε : ℝ} (hε : 0 < ε) :
    Integrable (fun p : E3 × E3 => kern ε p.1 p.2) ((volume : Measure E3).prod ν) := by
  have hm : AEStronglyMeasurable (fun p : E3 × E3 => kern ε p.1 p.2)
      ((volume : Measure E3).prod ν) := by
    unfold kern
    exact (by fun_prop : Continuous fun p : E3 × E3 => (π / ε) ^ ((3:ℝ) / 2) *
      (rexp (-π ^ 2 * ‖p.2 - p.1‖ ^ 2 / ε) + rexp (-π ^ 2 * ‖-p.2 - p.1‖ ^ 2 / ε)) / 2)
      |>.aestronglyMeasurable
  rw [integrable_prod_iff' hm]
  refine ⟨Filter.Eventually.of_forall fun ξ => kern_slice hε ξ, ?_⟩
  have : (fun ξ => ∫ w, ‖kern ε (w, ξ).1 (w, ξ).2‖) = fun _ => ∫ w, kern ε w 0 := by
    funext ξ
    simp only [Real.norm_eq_abs, abs_of_nonneg (kern_nonneg ε _ ξ hε)]
    exact kern_slice_integral hε ξ
  rw [this]
  exact integrable_const _

lemma damp_fourier_integrable {ε : ℝ} (hε : 0 < ε) :
    Integrable (𝓕 (fun x => (damp ν ε x : ℂ))) := by
  have : 𝓕 (fun x => (damp ν ε x : ℂ)) = fun w => ((∫ ξ, kern ε w ξ ∂ν : ℝ) : ℂ) :=
    funext (damp_fourier ν hε)
  rw [this]
  exact (kern_prod_int ν hε).integral_prod_left.ofReal

end

end LJG
