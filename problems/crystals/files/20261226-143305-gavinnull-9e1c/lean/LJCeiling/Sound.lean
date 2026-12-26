import LJCeiling.BallSound
import LJCeiling.Interp

/-!
# Soundness of `lowerAt`, of the bisection, and of the tail bound
-/

open Real

namespace LJC

/-- The real shells `(n/100, wn/wd)`. -/
noncomputable def rowsR (l : List (ℕ × ℕ × ℕ × ℕ)) : List (ℝ × ℝ) :=
  l.map fun c => ((c.1 : ℝ) / 100, (c.2.1 : ℝ) / c.2.2.1)

noncomputable def shellsR : List (ℝ × ℝ) := rowsR cert

noncomputable def tauR : ℝ := (tauN : ℝ) / tauD

def rowOK (s : ℕ × ℕ × ℕ × ℕ) : Bool :=
  decide (0 < s.1) && decide (0 < s.2.2.1) &&
  decide (s.2.2.2 * (s.2.2.1 * s.1) ≤ Q * 100 * s.2.1) &&
  decide (Q * 100 * s.2.1 < (s.2.2.2 + 1) * (s.2.2.1 * s.1))

def chainOK : ℕ → List (ℕ × ℕ × ℕ × ℕ) → Bool
  | _, [] => true
  | p, s :: l => decide (p ≤ s.1) && decide (s.1 < p + 512) && rowOK s && chainOK s.1 l

theorem cert_chainOK : chainOK 0 cert = true := by decide +kernel

theorem tau_pos : 0 < tauD ∧ 0 ≤ tauN := by decide +kernel

lemma tauR_nonneg : 0 ≤ tauR := by unfold tauR; positivity

/-- One shell: `w sin(k r)/(k r) ≥ (A (y − e) − Q)/(Q² k)`. -/
lemma shell_term (s : ℕ × ℕ × ℕ × ℕ) (hs : rowOK s = true) {k : ℝ} (hk : 0 < k) (z : CB)
    (hz : z.Approx (s.1 * (k / 100))) :
    ((s.2.2.2 : ℤ) * (z.y - z.e) - Q : ℤ) / ((Q : ℝ) * Q * k)
      ≤ (s.2.1 : ℝ) / s.2.2.1 * (sin (k * ((s.1 : ℝ) / 100)) / (k * ((s.1 : ℝ) / 100))) := by
  obtain ⟨n, wn, wd, A⟩ := s
  simp only [rowOK, Bool.and_eq_true, decide_eq_true_eq] at hs
  obtain ⟨⟨⟨hn, hwd⟩, hA1⟩, hA2⟩ := hs
  simp only at hz ⊢
  have hQ := Q_pos
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have hwd' : (0:ℝ) < wd := by exact_mod_cast hwd
  have hA1' : (A : ℝ) * (wd * n) ≤ Q * 100 * wn := by exact_mod_cast hA1
  have hA2' : (Q : ℝ) * 100 * wn < (A + 1) * (wd * n) := by exact_mod_cast hA2
  set a : ℝ := 100 * wn / (wd * n) with ha
  have hpos : (0:ℝ) < wd * n := by positivity
  have haA1 : (A : ℝ) ≤ Q * a := by rw [ha, mul_div_assoc', le_div_iff₀ hpos]; linarith
  have haA2 : Q * a < A + 1 := by rw [ha, mul_div_assoc', div_lt_iff₀ hpos]; linarith
  have hsin := approx_im hz
  have harg : (n : ℝ) * (k / 100) = k * (n / 100) := by ring
  rw [harg] at hsin
  set σ := sin (k * ((n : ℝ) / 100))
  have hσ1 : -1 ≤ σ := neg_one_le_sin _
  have hσlo : (z.y : ℝ) / Q - z.e / Q ≤ σ := by linarith [(abs_le.1 hsin).2, (abs_le.1 hsin).1]
  have hA0 : (0:ℝ) ≤ A := Nat.cast_nonneg A
  -- a σ ≥ (A (y − e) − Q)/Q²
  have key : ((A : ℝ) * (z.y - z.e) - Q) / ((Q : ℝ) ^ 2) ≤ a * σ := by
    rw [div_le_iff₀ (by positivity)]
    have h1 : (A : ℝ) * ((z.y : ℝ) - z.e) ≤ A * (Q * σ) := by
      apply mul_le_mul_of_nonneg_left _ hA0
      have := mul_le_mul_of_nonneg_left hσlo hQ.le
      rw [mul_sub, mul_div_cancel₀ _ hQ.ne', mul_div_cancel₀ _ hQ.ne'] at this
      linarith
    have h2 : (Q * a - A) * σ ≥ -(Q * a - A) := by nlinarith
    nlinarith
  have e : (wn : ℝ) / wd * (σ / (k * (n / 100))) = a * σ / k := by
    rw [ha]; field_simp
  rw [e, div_le_div_iff₀ (by positivity) hk]
  have := mul_le_mul_of_nonneg_right key hk.le
  push_cast
  calc ((A : ℝ) * (z.y - z.e) - Q) * k = ((A : ℝ) * (z.y - z.e) - Q) / (Q : ℝ) ^ 2 * k * (Q ^ 2) := by
        field_simp
    _ ≤ a * σ * k * Q ^ 2 := by gcongr
    _ = _ := by ring

lemma evalShells_le (T : List CB) {k : ℝ} (hk : 0 < k) (hT : TableOK T (k / 100))
    (hTl : T.length = 9) : ∀ (l : List (ℕ × ℕ × ℕ × ℕ)) (c : CB) (p : ℕ),
    c.Approx (p * (k / 100)) → chainOK p l = true →
    (evalShells T c p l : ℝ) / ((Q : ℝ) * Q * k) ≤ shellSum k (rowsR l) := by
  intro l
  induction l with
  | nil => intro c p _ _; simp [evalShells, shellSum, rowsR]
  | cons s l ih =>
    intro c p hc hch
    simp only [chainOK, Bool.and_eq_true, decide_eq_true_eq] at hch
    obtain ⟨⟨⟨hps, hlt⟩, hrow⟩, hrest⟩ := hch
    have hd : s.1 - p < 2 ^ T.length := by rw [hTl]; omega
    have hc' := mulBits_approx T (k / 100) (p * (k / 100)) c (s.1 - p) hT hc hd
    have hang : (p : ℝ) * (k / 100) + ((s.1 - p : ℕ) : ℝ) * (k / 100) = s.1 * (k / 100) := by
      rw [Nat.cast_sub hps]; ring
    rw [hang] at hc'
    have h1 := shell_term s hrow hk _ hc'
    have h2 := ih _ s.1 hc' hrest
    simp only [evalShells, shellSum, rowsR, List.map_cons] at h2 ⊢
    push_cast at h1 h2 ⊢
    rw [add_div]
    exact add_le_add h1 h2

lemma ball_term {k : ℝ} (hk : 0 < k) (z : CB) (hz : z.Approx (0 + (500 : ℕ) * (k / 100))) :
    -(tauR * ((z.y + z.e : ℤ) : ℝ) / ((Q : ℝ) * (k * k * k))) + tauR * 5 * ((z.x - z.e : ℤ) : ℝ) / ((Q : ℝ) * (k * k))
      ≤ -(tauR * ballFT 5 k) := by
  have hQ := Q_pos
  have h5 : (0:ℝ) + (500 : ℕ) * (k / 100) = k * 5 := by push_cast; ring
  rw [h5] at hz
  have hs := approx_im hz
  have hc := approx_re hz
  have hτ := tauR_nonneg
  have hs' : sin (k * 5) ≤ ((z.y + z.e : ℤ) : ℝ) / Q := by
    push_cast; rw [add_div]; linarith [(abs_le.1 hs).2]
  have hc' : ((z.x - z.e : ℤ) : ℝ) / Q ≤ cos (k * 5) := by
    push_cast; rw [sub_div]; linarith [(abs_le.1 hc).1]
  unfold ballFT
  have e1 : -(tauR * ((sin (k * 5) - k * 5 * cos (k * 5)) / k ^ 3))
      = -(tauR * sin (k * 5)) / k ^ 3 + tauR * 5 * cos (k * 5) / k ^ 2 := by
    field_simp; ring
  rw [e1]
  have t1 : -(tauR * ((z.y + z.e : ℤ) : ℝ) / ((Q : ℝ) * (k * k * k))) ≤ -(tauR * sin (k * 5)) / k ^ 3 := by
    rw [show -(tauR * ((z.y + z.e : ℤ) : ℝ) / ((Q : ℝ) * (k * k * k)))
      = -(tauR * (((z.y + z.e : ℤ) : ℝ) / Q)) / k ^ 3 by field_simp]
    gcongr
  have t2 : tauR * 5 * ((z.x - z.e : ℤ) : ℝ) / ((Q : ℝ) * (k * k)) ≤ tauR * 5 * cos (k * 5) / k ^ 2 := by
    rw [show tauR * 5 * ((z.x - z.e : ℤ) : ℝ) / ((Q : ℝ) * (k * k))
      = tauR * 5 * (((z.x - z.e : ℤ) : ℝ) / Q) / k ^ 2 by field_simp]
    gcongr
  linarith

lemma table_length (n : ℕ) : ∀ z, (table n z).length = n := by
  induction n with
  | zero => intro z; rfl
  | succ n ih => intro z; simp [table, ih]

/-- `lowerAt` is a lower bound of `Fhat` on `(0, 256]`. -/
theorem lowerAt_le (k : ℚ) (hk0 : 0 < k) (hk : k ≤ 256) :
    (lowerAt k : ℝ) ≤ Fhat shellsR 5 tauR k := by
  have hkR : (0:ℝ) < k := by exact_mod_cast hk0
  have hnum : 0 < k.num := Rat.num_pos.2 hk0
  have hden : (0:ℝ) < k.den := by exact_mod_cast k.den_pos
  have hkq : (k : ℝ) = (k.num.toNat : ℝ) / k.den := by
    rw [Rat.cast_def]; congr 1
    have := Int.toNat_of_nonneg hnum.le
    exact_mod_cast this.symm
  -- the base point
  set D := k.den * 100 * 2 ^ Lsq with hD
  have hDpos : 0 < D := by positivity
  have hmD : k.num.toNat ≤ D := by
    have h1 : (k.num.toNat : ℝ) ≤ 256 * k.den := by
      have := hkq ▸ (show (k : ℝ) ≤ 256 by exact_mod_cast hk)
      rwa [div_le_iff₀ hden] at this
    have h2 : (256 : ℝ) * k.den ≤ D := by
      rw [hD]; push_cast; unfold Lsq; nlinarith
    exact_mod_cast h1.trans h2
  have hb := base_approx _ _ hDpos hmD
  have hw := sqIter_approx Lsq _ _ hb
  have hang : (2:ℝ) ^ Lsq * ((k.num.toNat : ℝ) / (D : ℕ)) = (k : ℝ) / 100 := by
    rw [hkq, hD]; push_cast; field_simp
  rw [hang] at hw
  have hT := table_ok 9 _ _ hw
  have hS := evalShells_le (table 9 (sqIter Lsq (base k.num.toNat D))) hkR hT (table_length 9 _)
    cert CB.one 0 (by simpa using CB.one_approx) cert_chainOK
  have hB := ball_term hkR (mulBits (table 9 (sqIter Lsq (base k.num.toNat D))) CB.one 500)
    (mulBits_approx _ _ 0 CB.one 500 hT CB.one_approx (by rw [table_length]; norm_num))
  have hlow : lowerAt k = 1 + ((evalShells (table 9 (sqIter Lsq (base k.num.toNat D))) CB.one 0 cert : ℤ) : ℚ)
        / ((Q : ℚ) * Q * k)
      - tauQ * (((mulBits (table 9 (sqIter Lsq (base k.num.toNat D))) CB.one 500).y
          + (mulBits (table 9 (sqIter Lsq (base k.num.toNat D))) CB.one 500).e : ℤ) : ℚ) / ((Q : ℚ) * (k * k * k))
      + tauQ * 5 * (((mulBits (table 9 (sqIter Lsq (base k.num.toNat D))) CB.one 500).x
          - (mulBits (table 9 (sqIter Lsq (base k.num.toNat D))) CB.one 500).e : ℤ) : ℚ) / ((Q : ℚ) * (k * k)) := by
    rw [lowerAt, if_neg (not_le.2 hk0)]
  rw [hlow]
  unfold Fhat shellsR
  have htau : ((tauQ : ℚ) : ℝ) = tauR := by unfold tauQ tauR; push_cast; rfl
  push_cast
  rw [htau]
  push_cast at hS hB
  linarith

theorem lowerAt_zero : (lowerAt 0 : ℝ) = Ftil shellsR 5 tauR 0 := by
  rw [Ftil_zero]
  · rw [lowerAt, if_pos le_rfl, f0]
    have hw : ∀ l : List (ℕ × ℕ × ℕ × ℕ),
        (((l.map fun c => (c.2.1 : ℚ) / c.2.2.1).sum : ℚ) : ℝ) = wsum (rowsR l) := by
      intro l; induction l with
      | nil => simp [wsum, rowsR]
      | cons s l ih =>
        simp only [List.map_cons, List.sum_cons, Rat.cast_add, wsum, rowsR] at ih ⊢
        rw [ih]; push_cast; ring
    simp only [Rat.cast_sub, Rat.cast_add, Rat.cast_one, Rat.cast_mul, Rat.cast_div, hw]
    rw [shellsR, tauR, tauQ]
    push_cast; ring
  · intro s hs
    simp only [shellsR, rowsR, List.mem_map] at hs
    obtain ⟨c, hc, rfl⟩ := hs
    have := cert_chainOK
    -- every radius is positive
    have hpos : ∀ l : List (ℕ × ℕ × ℕ × ℕ), ∀ p, chainOK p l = true → ∀ c ∈ l, 0 < c.1 := by
      intro l; induction l with
      | nil => simp
      | cons s l ih =>
        intro p hch c hc
        simp only [chainOK, rowOK, Bool.and_eq_true, decide_eq_true_eq] at hch
        rcases List.mem_cons.1 hc with h | h
        · subst h; exact hch.1.2.1.1.1
        · exact ih _ hch.2 c h
    have := hpos cert 0 cert_chainOK c hc
    simp only; positivity

lemma cover_base (F : ℝ → ℝ) (θ M : ℚ) (Mr : ℝ) (hM : Mr ≤ (M : ℝ) / 2)
    (hint : ∀ a b k : ℝ, a ≤ k → k ≤ b → min (F a) (F b) - Mr * (b - a) ^ 2 / 4 ≤ F k)
    (a b la lb : ℚ) (hla : (la : ℝ) ≤ F a) (hlb : (lb : ℝ) ≤ F b)
    (h : θ + M * ((b - a) * (b - a)) / 8 ≤ la ∧ θ + M * ((b - a) * (b - a)) / 8 ≤ lb)
    (k : ℝ) (hak : (a : ℝ) ≤ k) (hkb : k ≤ b) : (θ : ℝ) ≤ F k := by
  have h1 : ((θ + M * ((b - a) * (b - a)) / 8 : ℚ) : ℝ) ≤ (la : ℝ) := by exact_mod_cast h.1
  have h2 : ((θ + M * ((b - a) * (b - a)) / 8 : ℚ) : ℝ) ≤ (lb : ℝ) := by exact_mod_cast h.2
  push_cast at h1 h2
  have h3 := hint a b k hak hkb
  have hmin : ((θ : ℝ) + M * ((b - a) * (b - a)) / 8) ≤ min (F a) (F b) :=
    le_min (h1.trans hla) (h2.trans hlb)
  have hsq : (0:ℝ) ≤ ((b : ℝ) - a) ^ 2 := sq_nonneg _
  have : Mr * ((b : ℝ) - a) ^ 2 / 4 ≤ (M : ℝ) * (((b : ℝ) - a) * ((b : ℝ) - a)) / 8 := by
    have := mul_le_mul_of_nonneg_right hM hsq
    nlinarith
  linarith

/-- Soundness of the bisection. `F` is any function with the interpolation bound and
with `lowerAt` below it on `[0, 256]`. -/
theorem cover_sound (F : ℝ → ℝ) (θ M : ℚ) (Mr : ℝ) (hM : Mr ≤ (M : ℝ) / 2)
    (hint : ∀ a b k : ℝ, a ≤ k → k ≤ b → min (F a) (F b) - Mr * (b - a) ^ 2 / 4 ≤ F k)
    (hlow : ∀ c : ℚ, 0 ≤ c → c ≤ 256 → (lowerAt c : ℝ) ≤ F c) :
    ∀ (n : ℕ) (a b la lb : ℚ), 0 ≤ a → a ≤ b → b ≤ 256 → (la : ℝ) ≤ F a → (lb : ℝ) ≤ F b →
      cover θ M n a b la lb = true → ∀ k : ℝ, (a : ℝ) ≤ k → k ≤ b → (θ : ℝ) ≤ F k := by
  intro n
  induction n with
  | zero =>
    intro a b la lb ha hab hb hla hlb hc k hak hkb
    simp only [cover] at hc
    split_ifs at hc with h
    exact cover_base F θ M Mr hM hint a b la lb hla hlb h k hak hkb
  | succ n ih =>
    intro a b la lb ha hab hb hla hlb hc k hak hkb
    simp only [cover] at hc
    split_ifs at hc with h
    · exact cover_base F θ M Mr hM hint a b la lb hla hlb h k hak hkb
    · rw [Bool.and_eq_true] at hc
      set c := (a + b) / 2 with hcdef
      have hac : a ≤ c := by rw [hcdef]; linarith
      have hcb : c ≤ b := by rw [hcdef]; linarith
      have hlc := hlow c (ha.trans hac) (hcb.trans hb)
      by_cases hk : k ≤ (c : ℝ)
      · exact ih a c la (lowerAt c) ha hac (hcb.trans hb) hla hlc hc.1 k hak hk
      · exact ih c b (lowerAt c) lb (ha.trans hac) hcb hb hlc hlb hc.2 k (not_le.1 hk).le hkb

/-! ## Tail -/

noncomputable def invSum (K : ℝ) : List (ℝ × ℝ) → ℝ
  | [] => 0
  | s :: l => s.2 / (K * s.1) + invSum K l

lemma shellSum_ge_tail {k K : ℝ} (hK : 0 < K) (hkK : K ≤ k) (S : List (ℝ × ℝ))
    (hS : ∀ s ∈ S, 0 < s.1 ∧ 0 ≤ s.2) : -invSum K S ≤ shellSum k S := by
  induction S with
  | nil => simp [invSum, shellSum]
  | cons s l ih =>
    obtain ⟨hr, hw⟩ := hS s (by simp)
    have h2 := ih fun t ht => hS t (by simp [ht])
    simp only [invSum, shellSum]
    have hk : 0 < k := hK.trans_le hkK
    have h1 : -(s.2 / (K * s.1)) ≤ s.2 * (sin (k * s.1) / (k * s.1)) := by
      have hpos : 0 < k * s.1 := by positivity
      have hs : -1 ≤ sin (k * s.1) := neg_one_le_sin _
      have : -(1 / (k * s.1)) ≤ sin (k * s.1) / (k * s.1) := by
        rw [neg_div', div_le_div_iff_of_pos_right hpos]; linarith
      have hle : 1 / (k * s.1) ≤ 1 / (K * s.1) :=
        one_div_le_one_div_of_le (by positivity) (by nlinarith)
      calc -(s.2 / (K * s.1)) = s.2 * (-(1 / (K * s.1))) := by ring
        _ ≤ s.2 * (-(1 / (k * s.1))) := by gcongr
        _ ≤ _ := mul_le_mul_of_nonneg_left this hw
    linarith

lemma ballFT_le {k K R : ℝ} (hK : 0 < K) (hkK : K ≤ k) (hR : 0 ≤ R) :
    ballFT R k ≤ 1 / K ^ 3 + R / K ^ 2 := by
  have hk : 0 < k := hK.trans_le hkK
  unfold ballFT
  have h1 : sin (k * R) ≤ 1 := sin_le_one _
  have h2 : -(k * R * cos (k * R)) ≤ k * R := by
    have h3 := neg_one_le_cos (k * R)
    have h4 : 0 ≤ k * R := by positivity
    nlinarith
  calc (sin (k * R) - k * R * cos (k * R)) / k ^ 3 ≤ (1 + k * R) / k ^ 3 := by
        gcongr; linarith
    _ = 1 / k ^ 3 + R / k ^ 2 := by field_simp
    _ ≤ 1 / K ^ 3 + R / K ^ 2 := by
        gcongr

end LJC
