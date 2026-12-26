import LJCeiling.Defs

/-!
# Projected-density form of `Fhat` and the interpolation bound

Projecting the radial measure on one axis gives a density `g` on `[−R, R]`; on each interval
between consecutive radii it is the quadratic `gq R τ C u = C − τ (R² − u²)/4`.
`Ftil k = 1 + 2 ∫₀^R g(u) cos(k u) du` is written as a sum over these pieces (`pieceSum`).
It equals `Fhat` for `k ≠ 0` and is defined at `k = 0` as well.

Interpolating `cos(k u)` linearly in `k` costs at most `u² (k−a)(b−k)/2`, which gives
`Ftil k ≥ min (Ftil a) (Ftil b) − Mfun · (b − a)²/4` with `Mfun ≥ ∫₀^R |g(u)| u² du`.
-/

open Real MeasureTheory Set

namespace LJC

noncomputable def gq (R τ C u : ℝ) : ℝ := C - τ * (R ^ 2 - u ^ 2) / 4

/-- `Σ wᵢ / (2 rᵢ)`. -/
noncomputable def csum : List (ℝ × ℝ) → ℝ
  | [] => 0
  | s :: l => s.2 / (2 * s.1) + csum l

/-- Pieces `[p, r₁], [r₁, r₂], …, [r_last, R]`. -/
noncomputable def pieceSum (R τ k : ℝ) : ℝ → List (ℝ × ℝ) → ℝ
  | p, [] => ∫ u in p..R, gq R τ 0 u * cos (k * u)
  | p, s :: l => (∫ u in p..s.1, gq R τ (csum (s :: l)) u * cos (k * u)) + pieceSum R τ k s.1 l

noncomputable def Ftil (S : List (ℝ × ℝ)) (R τ k : ℝ) : ℝ := 1 + 2 * pieceSum R τ k 0 S

/-- Curvature bound: `Σ (max |g| on the piece) · ∫ u²` over the pieces. -/
noncomputable def Mfun (R τ : ℝ) : ℝ → List (ℝ × ℝ) → ℝ
  | p, [] => max |gq R τ 0 p| |gq R τ 0 R| * (R ^ 3 - p ^ 3) / 3
  | p, s :: l => max |gq R τ (csum (s :: l)) p| |gq R τ (csum (s :: l)) s.1|
      * (s.1 ^ 3 - p ^ 3) / 3 + Mfun R τ s.1 l

def SortedFrom (R : ℝ) : ℝ → List (ℝ × ℝ) → Prop
  | p, [] => p ≤ R
  | p, s :: l => p ≤ s.1 ∧ SortedFrom R s.1 l

/-! ## Closed forms -/

/-- `I k x = ∫₀ˣ cos(k u) du`, `J R k x = ∫₀ˣ (R² − u²) cos(k u) du`. -/
noncomputable def Ic (k x : ℝ) : ℝ := ∫ u in (0:ℝ)..x, cos (k * u)
noncomputable def Jc (R k x : ℝ) : ℝ := ∫ u in (0:ℝ)..x, (R ^ 2 - u ^ 2) * cos (k * u)

lemma cint (k p q : ℝ) : IntervalIntegrable (fun u => cos (k * u)) volume p q :=
  (by fun_prop : Continuous fun u : ℝ => cos (k * u)).intervalIntegrable _ _

lemma qint (R k p q : ℝ) : IntervalIntegrable (fun u => (R ^ 2 - u ^ 2) * cos (k * u)) volume p q :=
  (by fun_prop : Continuous fun u : ℝ => (R ^ 2 - u ^ 2) * cos (k * u)).intervalIntegrable _ _

lemma piece_eq (R τ C k p q : ℝ) :
    ∫ u in p..q, gq R τ C u * cos (k * u)
      = C * (Ic k q - Ic k p) - τ / 4 * (Jc R k q - Jc R k p) := by
  have e : (fun u => gq R τ C u * cos (k * u))
      = fun u => C * cos (k * u) - τ / 4 * ((R ^ 2 - u ^ 2) * cos (k * u)) := by
    funext u; unfold gq; ring
  rw [e, intervalIntegral.integral_sub ((cint k p q).const_mul _) ((qint R k p q).const_mul _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
  unfold Ic Jc
  rw [intervalIntegral.integral_interval_sub_left (cint k 0 q) (cint k 0 p),
    intervalIntegral.integral_interval_sub_left (qint R k 0 q) (qint R k 0 p)]

/-- `Σ (wᵢ/2rᵢ) (I rᵢ − I p)`. -/
noncomputable def isum (k p : ℝ) : List (ℝ × ℝ) → ℝ
  | [] => 0
  | s :: l => s.2 / (2 * s.1) * (Ic k s.1 - Ic k p) + isum k p l

lemma isum_shift (k p q : ℝ) (l : List (ℝ × ℝ)) :
    isum k q l + csum l * (Ic k q - Ic k p) = isum k p l := by
  induction l with
  | nil => simp [isum, csum]
  | cons s l ih => simp only [isum, csum]; linear_combination ih

lemma pieceSum_eq (R τ k : ℝ) (S : List (ℝ × ℝ)) : ∀ p : ℝ,
    pieceSum R τ k p S = isum k p S - τ / 4 * (Jc R k R - Jc R k p) := by
  induction S with
  | nil => intro p; simp only [pieceSum, isum, piece_eq]; ring
  | cons s l ih =>
    intro p
    simp only [pieceSum, piece_eq, ih, isum, csum]
    have := isum_shift k p s.1 l
    linear_combination this

lemma Ic_eq {k : ℝ} (hk : k ≠ 0) (x : ℝ) : Ic k x = sin (k * x) / k := by
  unfold Ic
  rw [intervalIntegral.integral_comp_mul_left (fun u => cos u) hk, integral_cos]
  simp [div_eq_inv_mul]

lemma Ic_zero (x : ℝ) : Ic 0 x = x := by simp [Ic]

lemma Jc_eq (R : ℝ) {k : ℝ} (hk : k ≠ 0) :
    Jc R k R = 2 * (sin (k * R) - k * R * cos (k * R)) / k ^ 3 := by
  unfold Jc
  have hd : ∀ x ∈ uIcc (0:ℝ) R, HasDerivAt
      (fun u => (R ^ 2 - u ^ 2) * sin (k * u) / k - 2 * u * cos (k * u) / k ^ 2
        + 2 * sin (k * u) / k ^ 3) ((R ^ 2 - x ^ 2) * cos (k * x)) x := by
    intro x _
    have h1 : HasDerivAt (fun u => sin (k * u)) (cos (k * x) * k) x := by
      simpa using ((hasDerivAt_id x).const_mul k).sin
    have h2 : HasDerivAt (fun u => cos (k * u)) (-sin (k * x) * k) x := by
      simpa using ((hasDerivAt_id x).const_mul k).cos
    have h3 : HasDerivAt (fun u : ℝ => R ^ 2 - u ^ 2) (-(2 * x)) x := by
      simpa using ((hasDerivAt_pow 2 x).const_sub (R ^ 2))
    have h4 : HasDerivAt (fun u : ℝ => 2 * u) 2 x := by
      simpa using (hasDerivAt_id x).const_mul (2:ℝ)
    have := ((h3.mul h1).div_const k).sub ((h4.mul h2).div_const (k ^ 2)) |>.add
      ((h1.const_mul 2).div_const (k ^ 3))
    convert this using 1
    field_simp
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd (qint R k 0 R)]
  simp only [mul_zero, sin_zero, cos_zero]
  field_simp
  ring

lemma Jc_zero (R : ℝ) : Jc R 0 R = 2 * R ^ 3 / 3 := by
  unfold Jc
  simp only [zero_mul, cos_zero, mul_one]
  rw [intervalIntegral.integral_sub intervalIntegrable_const
    ((continuous_pow 2).intervalIntegrable _ _)]
  simp [integral_pow]
  ring

lemma Ic_self (k : ℝ) : Ic k 0 = 0 := by simp [Ic]
lemma Jc_self (R k : ℝ) : Jc R k 0 = 0 := by simp [Jc]

lemma isum_eq_shellSum {k : ℝ} (hk : k ≠ 0) (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, s.1 ≠ 0) :
    2 * isum k 0 S = shellSum k S := by
  induction S with
  | nil => simp [isum, shellSum]
  | cons s l ih =>
    have hs : s.1 ≠ 0 := hS s (by simp)
    have := ih fun t ht => hS t (by simp [ht])
    simp only [isum, shellSum, Ic_eq hk, mul_zero, sin_zero, zero_div, sub_zero]
    rw [← this]
    field_simp

lemma Ftil_eq_Fhat (S : List (ℝ × ℝ)) (R τ : ℝ) {k : ℝ} (hk : k ≠ 0) (hS : ∀ s ∈ S, s.1 ≠ 0) :
    Ftil S R τ k = Fhat S R τ k := by
  unfold Ftil Fhat ballFT
  rw [pieceSum_eq, Jc_eq R hk, Jc_self, ← isum_eq_shellSum hk S hS]
  ring

/-- `Σ wᵢ` -/
noncomputable def wsum : List (ℝ × ℝ) → ℝ
  | [] => 0
  | s :: l => s.2 + wsum l

lemma isum_zero (S : List (ℝ × ℝ)) (hS : ∀ s ∈ S, s.1 ≠ 0) : 2 * isum 0 0 S = wsum S := by
  induction S with
  | nil => simp [isum, wsum]
  | cons s l ih =>
    have hs : s.1 ≠ 0 := hS s (by simp)
    have := ih fun t ht => hS t (by simp [ht])
    simp only [isum, wsum, Ic_zero]
    rw [← this]
    field_simp
    ring

lemma Ftil_zero (S : List (ℝ × ℝ)) (R τ : ℝ) (hS : ∀ s ∈ S, s.1 ≠ 0) :
    Ftil S R τ 0 = 1 + wsum S - τ * R ^ 3 / 3 := by
  unfold Ftil
  rw [pieceSum_eq, Jc_zero, Jc_self, ← isum_zero S hS]
  ring

/-! ## Interpolation -/

lemma convex_aux (u : ℝ) (σ : ℝ) (hσ : |σ| ≤ 1) :
    ConvexOn ℝ univ (fun t : ℝ => σ * cos (t * u) + u ^ 2 * t ^ 2 / 2) := by
  have hd : ∀ t, HasDerivAt (fun t : ℝ => σ * cos (t * u) + u ^ 2 * t ^ 2 / 2)
      (-(σ * u) * sin (t * u) + u ^ 2 * t) t := by
    intro t
    have h1 : HasDerivAt (fun t : ℝ => cos (t * u)) (-sin (t * u) * u) t := by
      simpa using ((hasDerivAt_id t).mul_const u).cos
    have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
    exact ((h1.const_mul σ).add ((h2.const_mul (u ^ 2)).div_const 2)).congr_deriv (by ring)
  have hd2 : ∀ t, HasDerivAt (fun t : ℝ => -(σ * u) * sin (t * u) + u ^ 2 * t)
      (-(σ * u ^ 2) * cos (t * u) + u ^ 2) t := by
    intro t
    have h1 : HasDerivAt (fun t : ℝ => sin (t * u)) (cos (t * u) * u) t := by
      simpa using ((hasDerivAt_id t).mul_const u).sin
    exact ((h1.const_mul (-(σ * u))).add ((hasDerivAt_id t).const_mul (u ^ 2))).congr_deriv
      (by simp; ring)
  have hderiv : deriv (fun t : ℝ => σ * cos (t * u) + u ^ 2 * t ^ 2 / 2)
      = fun t => -(σ * u) * sin (t * u) + u ^ 2 * t := funext fun t => (hd t).deriv
  refine convexOn_univ_of_deriv2_nonneg (fun t => (hd t).differentiableAt) ?_ ?_
  · rw [hderiv]; exact fun t => (hd2 t).differentiableAt
  · intro t
    rw [Function.iterate_succ, Function.iterate_one, Function.comp_apply, hderiv, (hd2 t).deriv]
    have hc := abs_le.1 hσ
    have := neg_one_le_cos (t * u)
    have := cos_le_one (t * u)
    have hu := sq_nonneg u
    nlinarith [mul_le_mul_of_nonneg_left (show σ * cos (t * u) ≤ 1 by
      nlinarith [abs_le.1 (abs_cos_le_one (t * u))]) hu]

lemma cos_interp (u a b k : ℝ) (hak : a ≤ k) (hkb : k ≤ b) :
    |(b - a) * cos (k * u) - ((b - k) * cos (a * u) + (k - a) * cos (b * u))|
      ≤ u ^ 2 * (k - a) * (b - k) * (b - a) / 2 := by
  rcases eq_or_lt_of_le (hak.trans hkb) with hab | hab
  · have h1 : k = a := le_antisymm (hab ▸ hkb) hak
    subst h1; rw [← hab]; simp
  have key : ∀ σ : ℝ, |σ| ≤ 1 →
      σ * ((b - a) * cos (k * u) - ((b - k) * cos (a * u) + (k - a) * cos (b * u)))
        ≤ u ^ 2 * (k - a) * (b - k) * (b - a) / 2 := by
    intro σ hσ
    have hba : 0 < b - a := sub_pos.2 hab
    have hba' : b - a ≠ 0 := hba.ne'
    have hc := (convex_aux u σ hσ).2 (mem_univ a) (mem_univ b)
      (div_nonneg (sub_nonneg.2 hkb) hba.le)
      (div_nonneg (sub_nonneg.2 hak) hba.le)
      (by field_simp; ring)
    simp only [smul_eq_mul] at hc
    have hx : (b - k) / (b - a) * a + (k - a) / (b - a) * b = k := by
      field_simp; ring
    rw [hx] at hc
    have h2 := mul_le_mul_of_nonneg_left hc hba.le
    have e1 : (b - a) * ((b - k) / (b - a) * (σ * cos (a * u) + u ^ 2 * a ^ 2 / 2)
        + (k - a) / (b - a) * (σ * cos (b * u) + u ^ 2 * b ^ 2 / 2))
        = (b - k) * (σ * cos (a * u) + u ^ 2 * a ^ 2 / 2)
          + (k - a) * (σ * cos (b * u) + u ^ 2 * b ^ 2 / 2) := by
      field_simp
    rw [e1] at h2
    linear_combination h2
  rw [abs_le]
  constructor
  · have := key (-1) (by simp); linarith
  · have := key 1 (by simp); linarith

lemma gq_mono (R τ C : ℝ) (hτ : 0 ≤ τ) {u v : ℝ} (hu : 0 ≤ u) (huv : u ≤ v) :
    gq R τ C u ≤ gq R τ C v := by
  unfold gq
  have : u ^ 2 ≤ v ^ 2 := pow_le_pow_left₀ hu huv 2
  nlinarith

lemma piece_interp (R τ C p q a b k : ℝ) (hτ : 0 ≤ τ) (hp : 0 ≤ p) (hpq : p ≤ q)
    (hak : a ≤ k) (hkb : k ≤ b) :
    |(b - a) * (∫ u in p..q, gq R τ C u * cos (k * u))
      - ((b - k) * (∫ u in p..q, gq R τ C u * cos (a * u))
        + (k - a) * ∫ u in p..q, gq R τ C u * cos (b * u))|
      ≤ (k - a) * (b - k) * (b - a) / 2 * (max |gq R τ C p| |gq R τ C q| * (q ^ 3 - p ^ 3) / 3) := by
  set B := max |gq R τ C p| |gq R τ C q|
  have hcont : ∀ t : ℝ, Continuous fun u => gq R τ C u * cos (t * u) := fun t => by
    unfold gq; fun_prop
  have hint : ∀ t : ℝ, IntervalIntegrable (fun u => gq R τ C u * cos (t * u)) volume p q :=
    fun t => (hcont t).intervalIntegrable _ _
  have e : (b - a) * (∫ u in p..q, gq R τ C u * cos (k * u))
      - ((b - k) * (∫ u in p..q, gq R τ C u * cos (a * u))
        + (k - a) * ∫ u in p..q, gq R τ C u * cos (b * u))
      = ∫ u in p..q, gq R τ C u * ((b - a) * cos (k * u)
          - ((b - k) * cos (a * u) + (k - a) * cos (b * u))) := by
    rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
      ← intervalIntegral.integral_const_mul,
      ← intervalIntegral.integral_add ((hint a).const_mul _) ((hint b).const_mul _),
      ← intervalIntegral.integral_sub ((hint k).const_mul _)
        (((hint a).const_mul _).add ((hint b).const_mul _))]
    congr 1; funext u; ring
  rw [e]
  have hbound : ∀ u ∈ Ioc p q, ‖gq R τ C u * ((b - a) * cos (k * u)
      - ((b - k) * cos (a * u) + (k - a) * cos (b * u)))‖
      ≤ B * (u ^ 2 * (k - a) * (b - k) * (b - a) / 2) := by
    intro u hu
    have hu0 : 0 ≤ u := hp.trans hu.1.le
    have hg : |gq R τ C u| ≤ B :=
      abs_le_max_abs_abs (gq_mono R τ C hτ hp hu.1.le) (gq_mono R τ C hτ hu0 hu.2)
    rw [Real.norm_eq_abs, abs_mul]
    exact mul_le_mul hg (cos_interp u a b k hak hkb) (abs_nonneg _) ((abs_nonneg _).trans hg)
  have hae : ∀ᵐ u ∂(volume : Measure ℝ), u ∈ Ioc p q → ‖gq R τ C u * ((b - a) * cos (k * u)
      - ((b - k) * cos (a * u) + (k - a) * cos (b * u)))‖
      ≤ B * (u ^ 2 * (k - a) * (b - k) * (b - a) / 2) := ae_of_all _ hbound
  have h := intervalIntegral.norm_integral_le_of_norm_le hpq hae
    ((by fun_prop : Continuous fun u : ℝ =>
      B * (u ^ 2 * (k - a) * (b - k) * (b - a) / 2)).intervalIntegrable p q)
  rw [Real.norm_eq_abs] at h
  refine h.trans (le_of_eq ?_)
  have e2 : (fun u : ℝ => B * (u ^ 2 * (k - a) * (b - k) * (b - a) / 2))
      = fun u => (B * ((k - a) * (b - k) * (b - a) / 2)) * u ^ 2 := by funext u; ring
  rw [e2, intervalIntegral.integral_const_mul, integral_pow]
  ring

lemma Mfun_nonneg (R τ : ℝ) (S : List (ℝ × ℝ)) : ∀ p : ℝ, 0 ≤ p → SortedFrom R p S →
    0 ≤ Mfun R τ p S := by
  induction S with
  | nil =>
    intro p hp h
    simp only [Mfun, SortedFrom] at *
    have : p ^ 3 ≤ R ^ 3 := pow_le_pow_left₀ hp h 3
    have : 0 ≤ max |gq R τ 0 p| |gq R τ 0 R| := (abs_nonneg _).trans (le_max_left _ _)
    apply div_nonneg _ (by norm_num); apply mul_nonneg <;> linarith
  | cons s l ih =>
    intro p hp h
    simp only [Mfun, SortedFrom] at *
    have h1 := ih s.1 (hp.trans h.1) h.2
    have : p ^ 3 ≤ s.1 ^ 3 := pow_le_pow_left₀ hp h.1 3
    have : 0 ≤ max |gq R τ (csum (s :: l)) p| |gq R τ (csum (s :: l)) s.1| :=
      (abs_nonneg _).trans (le_max_left _ _)
    have : 0 ≤ max |gq R τ (csum (s :: l)) p| |gq R τ (csum (s :: l)) s.1|
        * (s.1 ^ 3 - p ^ 3) / 3 := by
      apply div_nonneg _ (by norm_num); apply mul_nonneg <;> linarith
    linarith

lemma pieceSum_interp (R τ a b k : ℝ) (hτ : 0 ≤ τ) (hak : a ≤ k) (hkb : k ≤ b)
    (S : List (ℝ × ℝ)) : ∀ p : ℝ, 0 ≤ p → SortedFrom R p S →
    |(b - a) * pieceSum R τ k p S - ((b - k) * pieceSum R τ a p S + (k - a) * pieceSum R τ b p S)|
      ≤ (k - a) * (b - k) * (b - a) / 2 * Mfun R τ p S := by
  induction S with
  | nil =>
    intro p hp h
    simp only [pieceSum, Mfun, SortedFrom] at *
    exact piece_interp R τ 0 p R a b k hτ hp h hak hkb
  | cons s l ih =>
    intro p hp h
    simp only [pieceSum, Mfun, SortedFrom] at *
    have h1 := piece_interp R τ (csum (s :: l)) p s.1 a b k hτ hp h.1 hak hkb
    have h2 := ih s.1 (hp.trans h.1) h.2
    calc _ = |((b - a) * (∫ u in p..s.1, gq R τ (csum (s :: l)) u * cos (k * u))
          - ((b - k) * (∫ u in p..s.1, gq R τ (csum (s :: l)) u * cos (a * u))
            + (k - a) * ∫ u in p..s.1, gq R τ (csum (s :: l)) u * cos (b * u)))
          + ((b - a) * pieceSum R τ k s.1 l
            - ((b - k) * pieceSum R τ a s.1 l + (k - a) * pieceSum R τ b s.1 l))| := by
          ring_nf
      _ ≤ _ := abs_add_le _ _
      _ ≤ _ := add_le_add h1 h2
      _ = _ := by ring

/-- The interpolation bound used by the bisection. -/
theorem Ftil_interp (S : List (ℝ × ℝ)) (R τ : ℝ) (hτ : 0 ≤ τ) (hS : SortedFrom R 0 S)
    {a b k : ℝ} (hak : a ≤ k) (hkb : k ≤ b) :
    min (Ftil S R τ a) (Ftil S R τ b) - Mfun R τ 0 S * (b - a) ^ 2 / 4 ≤ Ftil S R τ k := by
  have hM := Mfun_nonneg R τ S 0 le_rfl hS
  have h := pieceSum_interp R τ a b k hτ hak hkb S 0 le_rfl hS
  rcases eq_or_lt_of_le (hak.trans hkb) with hab | hab
  · have h1 : k = a := le_antisymm (hab ▸ hkb) hak
    subst h1
    have := min_le_left (Ftil S R τ k) (Ftil S R τ b)
    nlinarith
  have hba : 0 < b - a := sub_pos.2 hab
  have hl := (abs_le.1 h).1
  have hprod : (k - a) * (b - k) ≤ (b - a) ^ 2 / 4 := by nlinarith [sq_nonneg (k - a - (b - k))]
  have hmin1 := min_le_left (Ftil S R τ a) (Ftil S R τ b)
  have hmin2 := min_le_right (Ftil S R τ a) (Ftil S R τ b)
  set m := min (Ftil S R τ a) (Ftil S R τ b)
  unfold Ftil at *
  have key : (b - a) * (m - Mfun R τ 0 S * (b - a) ^ 2 / 4)
      ≤ (b - a) * (1 + 2 * pieceSum R τ k 0 S) := by
    have hka : 0 ≤ k - a := sub_nonneg.2 hak
    have hbk : 0 ≤ b - k := sub_nonneg.2 hkb
    have t1 : (b - k) * m ≤ (b - k) * (1 + 2 * pieceSum R τ a 0 S) :=
      mul_le_mul_of_nonneg_left hmin1 hbk
    have t2 : (k - a) * m ≤ (k - a) * (1 + 2 * pieceSum R τ b 0 S) :=
      mul_le_mul_of_nonneg_left hmin2 hka
    have t3 : (k - a) * (b - k) * (b - a) * Mfun R τ 0 S
        ≤ (b - a) ^ 2 / 4 * (b - a) * Mfun R τ 0 S :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hprod hba.le) hM
    nlinarith
  exact le_of_mul_le_mul_left key hba

end LJC
