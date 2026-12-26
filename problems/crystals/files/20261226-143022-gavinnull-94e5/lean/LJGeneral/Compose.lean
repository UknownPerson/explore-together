import LJCeiling.AnalyticC
import LJGeneral.Limit

/-!
# Composition with the restricted-class development `LJCeiling`

* `pairing_of_dual`: the restricted pairing inequality, proved from the `LJCeiling` lemmas
  (the steps of `LJC.weak_duality` that do not use `H ≤ V`).
* `weak_duality_general`: the conclusion of `LJC.weak_duality` for every `H = bochner ν`,
  `ν` a finite measure, with the same hypotheses on `S, R, τ` and `Fhat`.
* `restricted_is_bochner`: every `H` satisfying the hypotheses of `LJC.weak_duality` is of this
  form, so `weak_duality_general` contains `LJC.weak_duality`.
* `weak_duality_posdef`: the statement for continuous positive-definite `H`, with Bochner's
  theorem (not in Mathlib) as an explicit hypothesis.
-/

open MeasureTheory Set Real LJ
open scoped RealInnerProductSpace FourierTransform ComplexOrder

namespace LJG

lemma Zw_eq : Zw = LJC.Zψ := rfl

lemma shellNum_eq (H : E3 → ℝ) (r : ℝ) : shellNum H r = LJC.shellNum H r := rfl

theorem pairing_of_dual (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (R τ : ℝ)
    (hR : 0 < R) (hτ : 0 ≤ τ) (hF : ∀ k : ℝ, 0 < k → 0 ≤ LJC.Fhat S R τ k) :
    RestrictedPairing S R τ := by
  intro H hc hi hFi hpos
  set g : E3 → ℝ := fun ξ => (𝓕 (fun x => (H x : ℂ)) ξ).re with hgdef
  have hg : Integrable g := hFi.re
  have hg0 : ∀ ξ, 0 ≤ g ξ := fun ξ => (Complex.le_def.1 (hpos ξ)).1
  have hlist : ∀ l : List (ℝ × ℝ), (∀ s ∈ l, 0 < s.1 ∧ 0 ≤ s.2) →
      Integrable (fun ξ => g ξ * LJC.shellSum (2 * π * ‖ξ‖) l) ∧
      LJC.Zψ * ∫ ξ, g ξ * LJC.shellSum (2 * π * ‖ξ‖) l
        = (l.map fun s => s.2 * LJC.shellNum H s.1).sum := by
    intro l
    induction l with
    | nil => intro _; simp [LJC.shellSum]
    | cons s l ih =>
      intro hl
      obtain ⟨hr, _⟩ := hl s (by simp)
      obtain ⟨i1, e1⟩ := ih (fun t ht => hl t (by simp [ht]))
      obtain ⟨i2, e2⟩ := LJC.shell_pair hc hi hFi hpos hr
      have hfun : (fun ξ => g ξ * LJC.shellSum (2 * π * ‖ξ‖) (s :: l))
          = fun ξ => s.2 * (g ξ * (sin (2 * π * ‖ξ‖ * s.1) / (2 * π * ‖ξ‖ * s.1)))
            + g ξ * LJC.shellSum (2 * π * ‖ξ‖) l := by
        funext ξ; simp only [LJC.shellSum]; ring
      rw [hfun]
      refine ⟨(i2.const_mul _).add i1, ?_⟩
      rw [integral_add (i2.const_mul _) i1, integral_const_mul, List.map_cons, List.sum_cons,
        ← e1, e2]
      ring
  obtain ⟨iS, eS⟩ := hlist S hS
  have hH0 : H 0 = ∫ ξ, g ξ := by
    rw [LJC.fourier_rep hc hi hFi hpos 0]
    simp [hgdef]
  obtain ⟨iB, eB⟩ := LJC.ball_pair hc hi hFi hpos hR
  have hcompl := integral_add_compl (μ := volume) Metric.isOpen_ball.measurableSet hi
    (s := Metric.ball (0:E3) R)
  have hHint := LJC.integral_nonneg_of_fourier hi hpos
  set Gb := ∫ ξ, g ξ * LJC.ballFT R (2 * π * ‖ξ‖) with hGbdef
  have hA : 0 ≤ ∫ ξ, g ξ * LJC.Fhat S R τ (2 * π * ‖ξ‖) := by
    refine integral_nonneg_of_ae ?_
    filter_upwards [LJC.ae_ne_zero] with ξ hξ
    have := norm_pos_iff.2 hξ
    exact mul_nonneg (hg0 ξ) (hF _ (by positivity))
  have hsplit : (fun ξ => g ξ * LJC.Fhat S R τ (2 * π * ‖ξ‖))
      = fun ξ => (g ξ + g ξ * LJC.shellSum (2 * π * ‖ξ‖) S)
        - τ * (g ξ * LJC.ballFT R (2 * π * ‖ξ‖)) := by
    funext ξ; unfold LJC.Fhat; ring
  have i1 : Integrable (fun ξ => g ξ + g ξ * LJC.shellSum (2 * π * ‖ξ‖) S) := hg.add iS
  have i2 : Integrable (fun ξ => τ * (g ξ * LJC.ballFT R (2 * π * ‖ξ‖))) := iB.const_mul τ
  rw [hsplit, integral_sub i1 i2, integral_add hg iS, integral_const_mul] at hA
  have hZ := LJC.Zψ_pos
  have hGb : -(4 * π * Gb) ≤ ∫ x in (Metric.ball (0:E3) R)ᶜ, H x := by
    rw [← eB]; linarith
  have hp : 0 < 4 * π := by positivity
  have hτG : -(τ * Gb) ≤ τ / (4 * π) * ∫ x in (Metric.ball (0:E3) R)ᶜ, H x := by
    rw [div_mul_eq_mul_div, le_div_iff₀ hp]
    nlinarith [mul_le_mul_of_nonneg_left hGb hτ]
  rw [Zw_eq]
  simp only [shellNum_eq]
  rw [← eS, hH0]
  have h2 := mul_nonneg hZ.le hA
  have h3 := mul_le_mul_of_nonneg_left hτG hZ.le
  have e3 : LJC.Zψ * (τ / (4 * π) * ∫ x in (Metric.ball (0:E3) R)ᶜ, H x)
      = LJC.Zψ * τ / (4 * π) * ∫ x in (Metric.ball (0:E3) R)ᶜ, H x := by ring
  rw [e3] at h3
  nlinarith [h2, h3]

/-- **General weak duality.** Same conclusion and dual hypotheses as `LJC.weak_duality`, for
every `H = bochner ν` with `ν` a finite (positive) measure: no continuity, integrability or
Fourier-integrability hypothesis on `H` beyond this representation. -/
theorem weak_duality_general (ν : Measure E3) [IsFiniteMeasure ν]
    (hle : ∀ x : E3, x ≠ 0 → bochner ν x ≤ V ‖x‖)
    (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (R τ : ℝ) (hR : 0 < R) (hτ : 0 ≤ τ)
    (hF : ∀ k : ℝ, 0 < k → 0 ≤ LJC.Fhat S R τ k) :
    0 ≤ bochner ν 0 + (S.map fun s => s.2 * V s.1).sum
      + τ * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by
  obtain ⟨iV, eV⟩ := LJC.exterior_V hR
  have h := general_of_pairing (pairing_of_dual S hS R τ hR hτ hF) hS hR hτ ν hle iV
  rw [eV] at h
  have hp : (4 * π) ≠ 0 := by positivity
  have e : τ / (4 * π) * (4 * π * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)))
      = τ * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by field_simp
  rw [e] at h
  exact h

/-- The restricted class of `LJC.weak_duality` is contained in the Bochner class. -/
theorem restricted_is_bochner (H : E3 → ℝ) (hc : Continuous H) (hi : Integrable H)
    (hFi : Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ) :
    ∃ ν : Measure E3, IsFiniteMeasure ν ∧ H = bochner ν := by
  set g : E3 → ℝ := fun ξ => (𝓕 (fun x => (H x : ℂ)) ξ).re with hgdef
  have hg : Integrable g := hFi.re
  have hg0 : ∀ ξ, 0 ≤ g ξ := fun ξ => (Complex.le_def.1 (hpos ξ)).1
  refine ⟨volume.withDensity (fun ξ => ENNReal.ofReal (g ξ)), ?_, ?_⟩
  · exact isFiniteMeasure_withDensity_ofReal hg.2
  · funext x
    rw [LJC.fourier_rep hc hi hFi hpos x, bochner,
      integral_withDensity_eq_integral_toReal_smul₀ hg.aemeasurable.ennreal_ofReal
        (Filter.Eventually.of_forall fun _ => ENNReal.ofReal_lt_top)]
    refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
    beta_reduce
    rw [ENNReal.toReal_ofReal (hg0 ξ), smul_eq_mul]

/-- `LJC.weak_duality` recovered from the general statement. -/
theorem weak_duality_restricted (H : E3 → ℝ) (hc : Continuous H) (hi : Integrable H)
    (hFi : Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ)
    (hle : ∀ x : E3, x ≠ 0 → H x ≤ V ‖x‖)
    (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (R τ : ℝ) (hR : 0 < R) (hτ : 0 ≤ τ)
    (hF : ∀ k : ℝ, 0 < k → 0 ≤ LJC.Fhat S R τ k) :
    0 ≤ H 0 + (S.map fun s => s.2 * V s.1).sum + τ * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by
  obtain ⟨ν, hν, rfl⟩ := restricted_is_bochner H hc hi hFi hpos
  exact weak_duality_general ν hle S hS R τ hR hτ hF

/-- Positive definiteness with real coefficients. -/
def PosDef (H : E3 → ℝ) : Prop :=
  ∀ (n : ℕ) (x : Fin n → E3) (c : Fin n → ℝ), 0 ≤ ∑ i, ∑ j, c i * c j * H (x i - x j)

/-- Bochner's theorem for real continuous even positive-definite functions on `ℝ³`, in the
normalisation of `bochner`. It is classical but not in Mathlib; here it is a named hypothesis. -/
def BochnerThm : Prop :=
  ∀ H : E3 → ℝ, Continuous H → PosDef H → (∀ x, H (-x) = H x) →
    ∃ ν : Measure E3, IsFiniteMeasure ν ∧ H = bochner ν

/-- Continuous positive-definite `H`, assuming Bochner's theorem. The evenness hypothesis is
removed by symmetrising: `(H(x) + H(−x))/2` is again continuous, positive definite, `≤ V`, and has
the same value at `0`. -/
theorem weak_duality_posdef (hB : BochnerThm) (H : E3 → ℝ) (hc : Continuous H) (hpd : PosDef H)
    (hle : ∀ x : E3, x ≠ 0 → H x ≤ V ‖x‖)
    (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) (R τ : ℝ) (hR : 0 < R) (hτ : 0 ≤ τ)
    (hF : ∀ k : ℝ, 0 < k → 0 ≤ LJC.Fhat S R τ k) :
    0 ≤ H 0 + (S.map fun s => s.2 * V s.1).sum + τ * (1 / (9 * R ^ 9) - 2 / (3 * R ^ 3)) := by
  set Hs : E3 → ℝ := fun x => (H x + H (-x)) / 2 with hHs
  have hcs : Continuous Hs := by simp only [hHs]; fun_prop
  have hpds : PosDef Hs := by
    intro n x c
    have h1 := hpd n x c
    have h2 := hpd n (fun i => -x i) c
    have e : ∑ i, ∑ j, c i * c j * Hs (x i - x j)
        = (∑ i, ∑ j, c i * c j * H (x i - x j)
          + ∑ i, ∑ j, c i * c j * H ((fun i => -x i) i - (fun i => -x i) j)) / 2 := by
      rw [eq_div_iff two_ne_zero, Finset.sum_mul, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.sum_mul, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      simp only [hHs]
      rw [show -x i - -x j = -(x i - x j) by abel]
      ring
    rw [e]; positivity
  have hev : ∀ x, Hs (-x) = Hs x := fun x => by simp only [hHs, neg_neg]; ring
  have hles : ∀ x : E3, x ≠ 0 → Hs x ≤ V ‖x‖ := by
    intro x hx
    have h1 := hle x hx
    have h2 := hle (-x) (neg_ne_zero.2 hx)
    rw [norm_neg] at h2
    simp only [hHs]; linarith
  obtain ⟨ν, hν, hνe⟩ := hB Hs hcs hpds hev
  have h := weak_duality_general ν (hνe ▸ hles) S hS R τ hR hτ hF
  rw [← hνe] at h
  simpa [hHs] using h

end LJG

#print axioms LJG.general_of_pairing
#print axioms LJG.weak_duality_general
#print axioms LJG.weak_duality_restricted
#print axioms LJG.weak_duality_posdef
