import Mathlib
import LJCeiling.Comp

/-!
# Soundness of the fixed-point complex balls

`z.Approx α` means `‖z.val − exp(iα)‖ ≤ z.e / Q`. Every operation of `Comp.lean` preserves
this invariant; the base case uses `Real.cos_bound` and `Real.sin_bound` from Mathlib.
-/

open Complex

namespace LJC

lemma Q_pos : (0:ℝ) < Q := by unfold Q; positivity

lemma Q_int_pos : (0:ℤ) < Q := by unfold Q; positivity

noncomputable def CB.val (z : CB) : ℂ := ⟨(z.x : ℝ) / Q, (z.y : ℝ) / Q⟩

def CB.Approx (z : CB) (α : ℝ) : Prop := ‖z.val - exp (α * I)‖ ≤ (z.e : ℝ) / Q

/-- Floor division by a positive integer. -/
lemma ediv_bounds (a d : ℤ) (hd : 0 < d) :
    ((a / d : ℤ) : ℝ) * d ≤ a ∧ (a : ℝ) < ((a / d : ℤ) : ℝ) * d + d := by
  have h1 := Int.emod_add_ediv_mul a d
  have h2 := Int.emod_nonneg a hd.ne'
  have h3 := Int.emod_lt_of_pos a hd
  constructor
  · have : (a / d) * d ≤ a := by linarith
    exact_mod_cast this
  · have : a < (a / d) * d + d := by linarith
    exact_mod_cast this

/-- Rounded-up natural division. -/
lemma nat_div_ceil (n d : ℕ) (hd : 0 < d) : (n : ℝ) / d ≤ ((n + d - 1) / d : ℕ) := by
  have h1 := Nat.div_add_mod (n + d - 1) d
  have h2 := Nat.mod_lt (n + d - 1) hd
  have h3 : n ≤ d * ((n + d - 1) / d) := by omega
  rw [div_le_iff₀ (by exact_mod_cast hd)]
  have : (n : ℝ) ≤ d * (((n + d - 1) / d : ℕ) : ℝ) := by exact_mod_cast h3
  linarith

/-- Rounded-down natural division. -/
lemma nat_div_floor (n d : ℕ) (hd : 0 < d) : (n : ℝ) / d < ((n / d : ℕ) : ℝ) + 1 := by
  have h1 := Nat.div_add_mod n d
  have h2 := Nat.mod_lt n hd
  have h3 : n < d * (n / d) + d := by omega
  rw [div_lt_iff₀ (by exact_mod_cast hd)]
  have : (n : ℝ) < d * ((n / d : ℕ) : ℝ) + d := by exact_mod_cast h3
  linarith

lemma floor_div_close (X N d : ℝ) (hd : 0 < d) (h1 : X * d ≤ N) (h2 : N < X * d + d) :
    |X - N / d| ≤ 1 := by
  have a1 : N / d - 1 < X := by rw [sub_lt_iff_lt_add, div_lt_iff₀ hd]; linarith
  have a2 : X ≤ N / d := by rw [le_div_iff₀ hd]; linarith
  rw [abs_le]; constructor <;> linarith

lemma norm_exp_I (α : ℝ) : ‖exp (α * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I α

lemma norm_le_re_im (z : ℂ) : ‖z‖ ≤ |z.re| + |z.im| := Complex.norm_le_abs_re_add_abs_im z

lemma CB.norm_val_le {z : CB} {α : ℝ} (h : z.Approx α) : ‖z.val‖ ≤ 1 + z.e / Q := by
  have := norm_sub_norm_le z.val (exp (α * I))
  rw [norm_exp_I] at this
  unfold CB.Approx at h
  linarith

lemma CB.one_approx : CB.one.Approx 0 := by
  have h : CB.one.val = 1 := by
    apply Complex.ext <;> simp [CB.one, CB.val, Q_pos.ne']
  rw [CB.Approx, h]; simp [CB.one]

/-- Rounding of a product: `|⌊X/Q⌋/Q − X/Q²| ≤ 1/Q`. -/
lemma round_err (X : ℤ) : |((X / (Q:ℤ) : ℤ) : ℝ) / Q - X / ((Q:ℝ) * Q)| ≤ 1 / (Q:ℝ) := by
  obtain ⟨h1, h2⟩ := ediv_bounds X Q Q_int_pos
  have hQ := Q_pos
  push_cast at h1 h2
  rw [abs_le]
  constructor
  · rw [show (-(1 / (Q:ℝ))) = -(Q:ℝ) / (Q * Q) by field_simp,
      show ((X / (Q:ℤ) : ℤ) : ℝ) / Q = ((X / (Q:ℤ) : ℤ) : ℝ) * Q / (Q * Q) by field_simp,
      ← sub_div]
    rw [div_le_div_iff_of_pos_right (by positivity)]
    linarith
  · rw [show (1 / (Q:ℝ)) = (Q:ℝ) / (Q * Q) by field_simp,
      show ((X / (Q:ℤ) : ℤ) : ℝ) / Q = ((X / (Q:ℤ) : ℤ) : ℝ) * Q / (Q * Q) by field_simp,
      ← sub_div]
    rw [div_le_div_iff_of_pos_right (by positivity)]
    linarith

lemma CB.mul_approx {a b : CB} {α β : ℝ} (ha : a.Approx α) (hb : b.Approx β) :
    (a.mul b).Approx (α + β) := by
  have hQ := Q_pos
  have hbn := CB.norm_val_le hb
  unfold CB.Approx at *
  set u := exp (α * I) with hu
  set v := exp (β * I) with hv
  have huv : exp (((α + β : ℝ) : ℂ) * I) = u * v := by
    rw [hu, hv, ← Complex.exp_add]; push_cast; ring_nf
  rw [huv]
  have hprod : ‖a.val * b.val - u * v‖ ≤ a.e / Q * (1 + b.e / Q) + b.e / Q := by
    have e : a.val * b.val - u * v = (a.val - u) * b.val + u * (b.val - v) := by ring
    rw [e]
    calc _ ≤ ‖(a.val - u) * b.val‖ + ‖u * (b.val - v)‖ := norm_add_le _ _
      _ = ‖a.val - u‖ * ‖b.val‖ + ‖u‖ * ‖b.val - v‖ := by rw [norm_mul, norm_mul]
      _ ≤ a.e / Q * (1 + b.e / Q) + 1 * (b.e / Q) := by
          rw [hu, norm_exp_I]
          gcongr
      _ = _ := by ring
  have hround : ‖(a.mul b).val - a.val * b.val‖ ≤ 2 / (Q:ℝ) := by
    refine (norm_le_re_im _).trans ?_
    have hre : ((a.mul b).val - a.val * b.val).re
        = ((((a.x * b.x - a.y * b.y) / (Q:ℤ) : ℤ) : ℝ) / Q
          - ((a.x * b.x - a.y * b.y : ℤ) : ℝ) / ((Q:ℝ) * Q)) := by
      simp only [CB.mul, CB.val, Complex.sub_re, Complex.mul_re]
      push_cast; field_simp
    have him : ((a.mul b).val - a.val * b.val).im
        = ((((a.x * b.y + a.y * b.x) / (Q:ℤ) : ℤ) : ℝ) / Q
          - ((a.x * b.y + a.y * b.x : ℤ) : ℝ) / ((Q:ℝ) * Q)) := by
      simp only [CB.mul, CB.val, Complex.sub_im, Complex.mul_im]
      push_cast; field_simp
    rw [hre, him]
    have := round_err (a.x * b.x - a.y * b.y)
    have := round_err (a.x * b.y + a.y * b.x)
    have h2 : (2:ℝ) / Q = 1 / Q + 1 / Q := by ring
    linarith
  have hfl := nat_div_floor (a.e * b.e) Q (by unfold Q; positivity)
  calc ‖(a.mul b).val - u * v‖
      ≤ ‖(a.mul b).val - a.val * b.val‖ + ‖a.val * b.val - u * v‖ := norm_sub_le_norm_sub_add_norm_sub _ _ _
    _ ≤ 2 / (Q:ℝ) + (a.e / Q * (1 + b.e / Q) + b.e / Q) := add_le_add hround hprod
    _ = (a.e + b.e + ((a.e * b.e : ℕ) : ℝ) / Q + 2) / Q := by push_cast; field_simp; ring
    _ ≤ (a.e + b.e + (((a.e * b.e / Q : ℕ) : ℝ) + 1) + 2) / Q := by gcongr
    _ = ((a.mul b).e : ℝ) / Q := by simp only [CB.mul]; push_cast; ring

/-- The Taylor step. -/
lemma base_approx (m D : ℕ) (hD : 0 < D) (hm : m ≤ D) : (base m D).Approx ((m : ℝ) / D) := by
  have hQ := Q_pos
  have hD' : (0:ℝ) < D := by exact_mod_cast hD
  set φ : ℝ := (m : ℝ) / D with hφ
  have hφ0 : 0 ≤ φ := by positivity
  have hφ1 : φ ≤ 1 := by rw [hφ, div_le_one hD']; exact_mod_cast hm
  have habs : |φ| ≤ 1 := by rw [abs_of_nonneg hφ0]; exact hφ1
  have hc := Real.cos_bound habs
  have hs := Real.sin_bound habs
  rw [abs_of_nonneg hφ0] at hc hs
  replace hs : |Real.sin φ - (φ - φ ^ 3 / 6)| ≤ φ ^ 4 * (5 / 96) := by
    refine hs.trans ?_
    have h4 := pow_nonneg hφ0 4
    have : φ ^ 5 = φ ^ 4 * φ := by ring
    rw [this]; nlinarith [mul_le_mul_of_nonneg_left hφ1 h4]
  -- the Taylor error, rounded up
  set c : ℕ := (5 * Q * m ^ 4 + 96 * D ^ 4 - 1) / (96 * D ^ 4) with hcdef
  have hceil : φ ^ 4 * (5 / 96) ≤ (c : ℝ) / Q := by
    have h := nat_div_ceil (5 * Q * m ^ 4) (96 * D ^ 4) (by positivity)
    rw [le_div_iff₀ hQ]
    have e : φ ^ 4 * (5 / 96) * Q = ((5 * Q * m ^ 4 : ℕ) : ℝ) / ((96 * D ^ 4 : ℕ) : ℝ) := by
      rw [hφ]; push_cast; field_simp
    rw [e]; exact h
  -- rounding of the two components
  obtain ⟨hx1, hx2⟩ := ediv_bounds (2 * (D : ℤ) ^ 2 * Q - (m : ℤ) ^ 2 * Q) (2 * (D : ℤ) ^ 2)
    (by positivity)
  obtain ⟨hy1, hy2⟩ := ediv_bounds (6 * (D : ℤ) ^ 2 * m * Q - (m : ℤ) ^ 3 * Q) (6 * (D : ℤ) ^ 3)
    (by positivity)
  set X := (2 * (D : ℤ) ^ 2 * Q - (m : ℤ) ^ 2 * Q) / (2 * (D : ℤ) ^ 2) with hX
  set Y := (6 * (D : ℤ) ^ 2 * m * Q - (m : ℤ) ^ 3 * Q) / (6 * (D : ℤ) ^ 3) with hY
  push_cast at hx1 hx2 hy1 hy2
  have hxr : |(X : ℝ) / Q - (1 - φ ^ 2 / 2)| ≤ 1 / (Q:ℝ) := by
    have e : (1 - φ ^ 2 / 2) = (2 * (D:ℝ) ^ 2 * Q - (m:ℝ) ^ 2 * Q) / (2 * (D:ℝ) ^ 2) / Q := by
      rw [hφ]; field_simp
    rw [e, ← sub_div, abs_div, abs_of_pos hQ]
    exact div_le_div_of_nonneg_right (floor_div_close _ _ _ (by positivity) hx1 hx2) hQ.le
  have hyr : |(Y : ℝ) / Q - (φ - φ ^ 3 / 6)| ≤ 1 / (Q:ℝ) := by
    have e : (φ - φ ^ 3 / 6) = (6 * (D:ℝ) ^ 2 * m * Q - (m:ℝ) ^ 3 * Q) / (6 * (D:ℝ) ^ 3) / Q := by
      rw [hφ]; field_simp
    rw [e, ← sub_div, abs_div, abs_of_pos hQ]
    exact div_le_div_of_nonneg_right (floor_div_close _ _ _ (by positivity) hy1 hy2) hQ.le
  unfold CB.Approx
  refine (norm_le_re_im _).trans ?_
  have hre : ((base m D).val - exp (φ * I)).re = (X : ℝ) / Q - Real.cos φ := by
    simp only [Complex.sub_re, Complex.exp_ofReal_mul_I_re, CB.val, base]
    rfl
  have him : ((base m D).val - exp (φ * I)).im = (Y : ℝ) / Q - Real.sin φ := by
    simp only [Complex.sub_im, Complex.exp_ofReal_mul_I_im, CB.val, base]
    rfl
  rw [hre, him]
  have e1 : |(X : ℝ) / Q - Real.cos φ| ≤ 1 / (Q:ℝ) + c / Q := by
    calc _ = |((X : ℝ) / Q - (1 - φ ^ 2 / 2)) - (Real.cos φ - (1 - φ ^ 2 / 2))| := by ring_nf
      _ ≤ |(X : ℝ) / Q - (1 - φ ^ 2 / 2)| + |Real.cos φ - (1 - φ ^ 2 / 2)| := abs_sub _ _
      _ ≤ _ := by linarith
  have e2 : |(Y : ℝ) / Q - Real.sin φ| ≤ 1 / (Q:ℝ) + c / Q := by
    calc _ = |((Y : ℝ) / Q - (φ - φ ^ 3 / 6)) - (Real.sin φ - (φ - φ ^ 3 / 6))| := by ring_nf
      _ ≤ |(Y : ℝ) / Q - (φ - φ ^ 3 / 6)| + |Real.sin φ - (φ - φ ^ 3 / 6)| := abs_sub _ _
      _ ≤ _ := by linarith
  have : ((base m D).e : ℝ) = 2 * c + 2 := by simp only [base]; push_cast; ring
  rw [this]
  calc _ ≤ (1 / (Q:ℝ) + c / Q) + (1 / (Q:ℝ) + c / Q) := add_le_add e1 e2
    _ = _ := by field_simp; ring

lemma sqIter_approx (n : ℕ) : ∀ (z : CB) (α : ℝ), z.Approx α → (sqIter n z).Approx (2 ^ n * α) := by
  induction n with
  | zero => intro z α h; simpa [sqIter] using h
  | succ n ih =>
    intro z α h
    have := ih (z.mul z) (α + α) (CB.mul_approx h h)
    simp only [sqIter]
    have e : (2:ℝ) ^ (n + 1) * α = 2 ^ n * (α + α) := by ring
    rw [e]; exact this

/-- `T = [t₀, t₁, …]` with `tⱼ ≈ exp(i 2ʲ α)`. -/
def TableOK : List CB → ℝ → Prop
  | [], _ => True
  | t :: l, α => t.Approx α ∧ TableOK l (2 * α)

lemma table_ok (n : ℕ) : ∀ (z : CB) (α : ℝ), z.Approx α → TableOK (table n z) α := by
  induction n with
  | zero => intro z α _; simp [table, TableOK]
  | succ n ih =>
    intro z α h
    refine ⟨h, ?_⟩
    have := ih (z.mul z) (α + α) (CB.mul_approx h h)
    rwa [two_mul]

lemma mulBits_approx (T : List CB) : ∀ (α β : ℝ) (c : CB) (d : ℕ), TableOK T α → c.Approx β →
    d < 2 ^ T.length → (mulBits T c d).Approx (β + d * α) := by
  induction T with
  | nil =>
    intro α β c d _ hc hd
    simp at hd; subst hd; simpa [mulBits] using hc
  | cons t l ih =>
    intro α β c d hT hc hd
    obtain ⟨ht, hl⟩ := hT
    have hd2 : d / 2 < 2 ^ l.length := by
      simp only [List.length_cons, pow_succ] at hd; omega
    have hdd : (d : ℝ) = 2 * ((d / 2 : ℕ) : ℝ) + ((d % 2 : ℕ) : ℝ) := by
      have := Nat.div_add_mod d 2; exact_mod_cast this.symm
    simp only [mulBits]
    split_ifs with h
    · have := ih (2 * α) (β + α) (c.mul t) (d / 2) hl (CB.mul_approx hc ht) hd2
      have e : β + (d : ℝ) * α = β + α + ((d / 2 : ℕ) : ℝ) * (2 * α) := by
        rw [hdd, h]; push_cast; ring
      rw [e]; exact this
    · have h0 : d % 2 = 0 := by omega
      have := ih (2 * α) β c (d / 2) hl hc hd2
      have e : β + (d : ℝ) * α = β + ((d / 2 : ℕ) : ℝ) * (2 * α) := by
        rw [hdd, h0]; push_cast; ring
      rw [e]; exact this

lemma approx_im {z : CB} {α : ℝ} (h : z.Approx α) : |Real.sin α - z.y / Q| ≤ z.e / Q := by
  unfold CB.Approx at h
  have := Complex.abs_im_le_norm (z.val - exp (α * I))
  have him : (z.val - exp (α * I)).im = z.y / Q - Real.sin α := by
    simp only [Complex.sub_im, Complex.exp_ofReal_mul_I_im, CB.val]
  rw [him] at this
  rw [abs_sub_comm]; linarith

lemma approx_re {z : CB} {α : ℝ} (h : z.Approx α) : |Real.cos α - z.x / Q| ≤ z.e / Q := by
  unfold CB.Approx at h
  have := Complex.abs_re_le_norm (z.val - exp (α * I))
  have hre : (z.val - exp (α * I)).re = z.x / Q - Real.cos α := by
    simp only [Complex.sub_re, Complex.exp_ofReal_mul_I_re, CB.val]
  rw [hre] at this
  rw [abs_sub_comm]; linarith

end LJC
