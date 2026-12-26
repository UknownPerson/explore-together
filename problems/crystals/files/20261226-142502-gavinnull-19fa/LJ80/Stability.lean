import LJStability.Stability
import LJ80.Cert
import LJ80.Bound

/-!
# The bound −9.131675567 for the three-dimensional Lennard-Jones energy per particle

Same argument as `LJStability/Stability.lean` (H. Pérez-Sánchez, MIT licence), with the
`lj-fixed-80` certificate: weight `κ² p(κ) e^{-κ}` with `p = pc80 / den80` of degree 80 and
scale `s = 2` instead of `11/10`. Generic lemmas (`int_list`, `sin_list`, `orig_list`,
`radial_fourier`, …) are reused from the original project.
-/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ80
open LJ

/-- Radial weight on the Fourier side. -/
noncomputable def W80 (k : ℝ) : ℝ := ev qc80 k * exp (-k)

lemma W80_continuous : Continuous W80 := by
  unfold W80; exact (ev_continuous _).mul (by fun_prop)

lemma W80_nonneg {k : ℝ} (hk : 0 ≤ k) : 0 ≤ W80 k := by
  have h : ev qc80 k = k ^ 2 * ev pc80 k := by simp [qc80]; ring
  unfold W80; rw [h]
  have := p_nonneg80 hk
  positivity

lemma W80_int (m : ℕ) : IntegrableOn (fun k => k ^ m * W80 k) (Ioi 0) := by
  refine (int_list qc80 m (f := fun _ => 1) continuous_const (by simp)).congr_fun
    (fun k _ => ?_) measurableSet_Ioi
  simp only [W80]; ring

/-- The positive-definite function. -/
noncomputable def H80 (x : E3) : ℝ := ∫ ξ : E3, W80 ‖ξ‖ * cos ⟪x, ξ⟫

lemma W80_integrable : Integrable (fun ξ : E3 => W80 ‖ξ‖) := by
  rw [integrable_fun_norm_addHaar (volume : Measure E3)]
  simpa using W80_int 2

lemma H80_zero : H80 0 = 4 * π * orig qc80 0 := by
  have h := integral_fun_norm_addHaar (volume : Measure E3) W80
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  have hm := orig_list qc80 0
  simp only [H80, inner_zero_left, cos_zero, mul_one]
  rw [h, hb]
  simp only [finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul, nsmul_eq_mul]
  have : ∫ y in Ioi (0:ℝ), y ^ (3 - 1) * W80 y = orig qc80 0 := by
    rw [← hm]
    refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
    simp only [W80]; ring
  rw [this]; push_cast; ring

/-- The minorant inequality `g ≤ V`, with `s = 2`. -/
lemma H80_le {x : E3} (hx : x ≠ 0) : H80 x ≤ 4 * π * den80 * V (2 * ‖x‖) := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h := radial_fourier W80 W80_continuous (by simpa using W80_int 1) (W80_int 2) hx
  rw [H80, h]
  set r := ‖x‖
  have hI : ∫ k in Ioi 0, k * sin (r * k) * W80 k
      = ∫ k in Ioi 0, k ^ (0 + 1) * ev qc80 k * exp (-k) * sin (r * k) :=
    integral_congr_ae (Filter.Eventually.of_forall fun k => by simp only [W80]; ring)
  have hs := sin_list r qc80 0
  rw [← hI] at hs
  set I := ∫ k in Ioi 0, k * sin (r * k) * W80 k
  have hQ := Q_nonneg80 (sq_nonneg r)
  have hp : ev [1, 1] (r ^ 2) = 1 + r ^ 2 := by simp
  simp only [bigQ80, ev_add, ev_smul, ev_mul, ev_pow, hp] at hQ
  set T := ev (sumG qc80 0) (r ^ 2)
  set m := qc80.length + 1 with hm
  have hm' : 0 + qc80.length + 1 = m := by omega
  rw [hm'] at hs
  have hP : 0 < (1 + r ^ 2) ^ m := by positivity
  have hIr : I / r * (1 + r ^ 2) ^ m = T := by
    rw [div_mul_eq_mul_div, hs]; field_simp
  have key : I / r ≤ den80 * V (2 * r) := by
    have e : (den80 * V (2 * r) - I / r) * ((1 + r ^ 2) ^ m * (4096 * r ^ 12))
        = den80 * (1 - 128 * r ^ 6) * (1 + r ^ 2) ^ m - 4096 * r ^ 12 * T := by
      rw [← hIr]
      have : (den80 * V (2 * r)) * (4096 * r ^ 12) = den80 * (1 - 128 * r ^ 6) := by
        unfold V; field_simp; ring
      linear_combination (1 + r ^ 2) ^ m * this
    have hq : 0 ≤ (den80 * V (2 * r) - I / r) * ((1 + r ^ 2) ^ m * (4096 * r ^ 12)) := by
      rw [e]
      simp only [ev_cons, ev_nil] at hQ
      push_cast at hQ
      refine hQ.trans_eq ?_
      ring
    have := nonneg_of_mul_nonneg_left hq (by positivity)
    linarith
  calc 4 * π / r * I = 4 * π * (I / r) := by ring
    _ ≤ 4 * π * (den80 * V (2 * r)) := by gcongr
    _ = _ := by ring

lemma H80_integrable (x : E3) : Integrable (fun ξ : E3 => W80 ‖ξ‖ * cos ⟪x, ξ⟫) :=
  W80_integrable.mul_bdd (c := 1)
    (by fun_prop : Continuous fun ξ : E3 => cos ⟪x, ξ⟫).aestronglyMeasurable
    (Filter.Eventually.of_forall fun _ => by simpa using abs_cos_le_one _)

/-- `H80` is positive definite. -/
lemma H80_posdef {N : ℕ} (y : Fin N → E3) : 0 ≤ ∑ i, ∑ j, H80 (y i - y j) := by
  have e : ∑ i, ∑ j, H80 (y i - y j)
      = ∫ ξ : E3, W80 ‖ξ‖ * ((∑ i, cos ⟪y i, ξ⟫) ^ 2 + (∑ i, sin ⟪y i, ξ⟫) ^ 2) := by
    simp only [H80]
    have h1 : ∀ i, ∑ j, ∫ ξ : E3, W80 ‖ξ‖ * cos ⟪y i - y j, ξ⟫
        = ∫ ξ : E3, ∑ j, W80 ‖ξ‖ * cos ⟪y i - y j, ξ⟫ := fun i =>
      (integral_finsetSum _ fun j _ => H80_integrable (y i - y j)).symm
    simp_rw [h1]
    rw [← integral_finsetSum _ fun i _ =>
      integrable_finsetSum _ fun j _ => H80_integrable (y i - y j)]
    refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
    simp only [inner_sub_left, cos_sub, ← Finset.mul_sum, Finset.sum_add_distrib, sq,
      Finset.sum_mul_sum]
  rw [e]
  exact integral_nonneg fun ξ => mul_nonneg (W80_nonneg (norm_nonneg _)) (by positivity)

/-- **Main theorem.** The Lennard-Jones energy of `N` distinct points of `ℝ³` is at least
`-9.131675567 N`; each pair is counted once. -/
theorem lennardJones_energy_ge80 {N : ℕ} (x : Fin N → E3) (hx : Function.Injective x) :
    -(9131675567 / 1000000000 : ℝ) * N ≤ ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
  set y : Fin N → E3 := fun i => (1 / 2 : ℝ) • x i with hy
  have hden : (0:ℝ) < den80 := by exact_mod_cast den80_pos
  have hpair : ∀ i j, i ≠ j → H80 (y i - y j) ≤ 4 * π * den80 * V (dist (x i) (x j)) := by
    intro i j hij
    have hne : y i - y j ≠ 0 := by
      rw [hy, ← smul_sub]
      exact smul_ne_zero (by norm_num) (sub_ne_zero.2 (hx.ne hij))
    have h := H80_le hne
    have hn : 2 * ‖y i - y j‖ = dist (x i) (x j) := by
      rw [hy, ← smul_sub, norm_smul, dist_eq_norm, Real.norm_of_nonneg (by norm_num)]
      ring
    rwa [hn] at h
  have hdiag : ∑ i, ∑ j, H80 (y i - y j)
      = N * H80 0 + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H80 (y j - y i) := by
    rw [Finset.sum_comm]
    have : ∀ i, ∑ j, H80 (y j - y i)
        = H80 0 + ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H80 (y j - y i) := by
      intro i
      rw [← Finset.sum_add_sum_compl ({i} : Finset (Fin N))]; simp
    simp_rw [this, Finset.sum_add_distrib]; simp
  have hoff : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H80 (y j - y i)
      ≤ ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), 4 * π * den80 * V (dist (x j) (x i)) :=
    Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j hj =>
      hpair j i (by simpa using hj)
  have hsym : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), 4 * π * den80 * V (dist (x j) (x i))
      = 4 * π * den80 * (2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))) := by
    rw [← Finset.sum_sum_Ioi_add_eq_sum_sum_off_diag
      (fun j i => 4 * π * den80 * V (dist (x j) (x i)))]
    simp only [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [dist_comm (x j) (x i)]; ring
  have hpos := H80_posdef y
  rw [hdiag, H80_zero] at hpos
  set E := ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))
  have h1 : 0 ≤ 4 * π * (N * orig qc80 0 + 2 * den80 * E) := by
    have := hoff.trans_eq hsym
    linarith
  have h2 : 0 ≤ (N:ℝ) * orig qc80 0 + 2 * den80 * E :=
    nonneg_of_mul_nonneg_right h1 (by positivity)
  have h3 : (1000000000:ℝ) * orig qc80 0 ≤ 2 * 9131675567 * den80 := by exact_mod_cast orig_le80
  have h4 : 0 ≤ (den80:ℝ) * (9131675567 / 1000000000 * N + E) := by
    nlinarith [mul_le_mul_of_nonneg_left h3 (Nat.cast_nonneg (α := ℝ) N)]
  have := nonneg_of_mul_nonneg_right h4 hden
  linarith

#print axioms lennardJones_energy_ge80

end LJ80
