import LJCeiling.Chunks
import LJCeiling.Checks

/-!
# Part 1: the dual certificate is feasible

`Fhat_ge_theta`: for every `k > 0`, `Fhat k ≥ θ = 1 − 1/λ` with `λ = 1.00326016176`, for the shells,
`τ` and `R = 5` of `dual-R5.json` (record crystal-two-point-limit).
-/

open Real

namespace LJC

lemma shells_pos : ∀ s ∈ shellsR, 0 < s.1 ∧ 0 ≤ s.2 := by
  have hrow : ∀ l : List (ℕ × ℕ × ℕ × ℕ), ∀ p, chainOK p l = true → ∀ c ∈ l, rowOK c = true := by
    intro l; induction l with
    | nil => simp
    | cons s l ih =>
      intro p hch c hc
      simp only [chainOK, Bool.and_eq_true] at hch
      rcases List.mem_cons.1 hc with h | h
      · subst h; exact hch.1.2
      · exact ih _ hch.2 c h
  intro s hs
  simp only [shellsR, rowsR, List.mem_map] at hs
  obtain ⟨c, hc, rfl⟩ := hs
  have h := hrow cert 0 cert_chainOK c hc
  simp only [rowOK, Bool.and_eq_true, decide_eq_true_eq] at h
  have h1 : (0:ℝ) < c.1 := by exact_mod_cast h.1.1.1
  have h2 : (0:ℝ) < c.2.2.1 := by exact_mod_cast h.1.1.2
  exact ⟨by positivity, by positivity⟩

lemma shells_ne : ∀ s ∈ shellsR, s.1 ≠ 0 := fun s hs => (shells_pos s hs).1.ne'

lemma Mr_le : Mfun 5 tauR 0 shellsR ≤ (Mbound : ℝ) / 2 := by
  have h : ((2 * MfunQ 5 tauQ 0 shellsQ : ℚ) : ℝ) ≤ (Mbound : ℝ) := by exact_mod_cast M_ok
  rw [Rat.cast_mul, Mfun_cast] at h
  rw [shellsR_eq, tauR_eq]
  push_cast at h
  linarith

lemma sortedR : SortedFrom 5 0 shellsR := by
  have := sorted_cast 5 shellsQ 0 sorted_ok
  rw [shellsR_eq]
  push_cast at this
  exact this

lemma lowerAt_le_Ftil (c : ℚ) (h0 : 0 ≤ c) (h1 : c ≤ 256) :
    (lowerAt c : ℝ) ≤ Ftil shellsR 5 tauR c := by
  rcases eq_or_lt_of_le h0 with h | h
  · subst h; rw [lowerAt_zero]; simp
  · rw [Ftil_eq_Fhat _ _ _ (by exact_mod_cast h.ne') shells_ne]
    exact lowerAt_le c h h1

/-- `θ ≤ Ftil` on a segment. -/
def SegOK (a b : ℝ) : Prop := ∀ k : ℝ, a ≤ k → k ≤ b → (thetaQ : ℝ) ≤ Ftil shellsR 5 tauR k

lemma glue {a b c : ℝ} (h1 : SegOK a b) (h2 : SegOK b c) : SegOK a c := by
  intro k hak hkc
  by_cases hk : k ≤ b
  · exact h1 k hak hk
  · exact h2 k (not_le.1 hk).le hkc

lemma seg (a b : ℚ) (h : chunkOK a b = true) (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ 256) :
    SegOK a b := by
  intro k hak hkb
  refine cover_sound (Ftil shellsR 5 tauR) thetaQ Mbound (Mfun 5 tauR 0 shellsR) Mr_le
    (fun a b k hak hkb => Ftil_interp shellsR 5 tauR tauR_nonneg sortedR hak hkb)
    lowerAt_le_Ftil 40 a b (lowerAt a) (lowerAt b) ha hab hb
    (lowerAt_le_Ftil a ha (hab.trans hb)) (lowerAt_le_Ftil b (ha.trans hab) hb) h k hak hkb

theorem Ftil_ge : SegOK 0 256 := by
  have s1 := seg 0 4 chunk_0_4 (by norm_num) (by norm_num) (by norm_num)
  have s2 := seg 4 8 chunk_4_8 (by norm_num) (by norm_num) (by norm_num)
  have s3 := seg 8 12 chunk_8_12 (by norm_num) (by norm_num) (by norm_num)
  have s4 := seg 12 16 chunk_12_16 (by norm_num) (by norm_num) (by norm_num)
  have s5 := seg 16 32 chunk_16_32 (by norm_num) (by norm_num) (by norm_num)
  have s6 := seg 32 48 chunk_32_48 (by norm_num) (by norm_num) (by norm_num)
  have s7 := seg 48 64 chunk_48_64 (by norm_num) (by norm_num) (by norm_num)
  have s8 := seg 64 80 chunk_64_80 (by norm_num) (by norm_num) (by norm_num)
  have s9 := seg 80 96 chunk_80_96 (by norm_num) (by norm_num) (by norm_num)
  have s10 := seg 96 112 chunk_96_112 (by norm_num) (by norm_num) (by norm_num)
  have s11 := seg 112 128 chunk_112_128 (by norm_num) (by norm_num) (by norm_num)
  have s12 := seg 128 144 chunk_128_144 (by norm_num) (by norm_num) (by norm_num)
  have s13 := seg 144 160 chunk_144_160 (by norm_num) (by norm_num) (by norm_num)
  have s14 := seg 160 176 chunk_160_176 (by norm_num) (by norm_num) (by norm_num)
  have s15 := seg 176 192 chunk_176_192 (by norm_num) (by norm_num) (by norm_num)
  have s16 := seg 192 208 chunk_192_208 (by norm_num) (by norm_num) (by norm_num)
  have s17 := seg 208 224 chunk_208_224 (by norm_num) (by norm_num) (by norm_num)
  have s18 := seg 224 240 chunk_224_240 (by norm_num) (by norm_num) (by norm_num)
  have s19 := seg 240 256 chunk_240_256 (by norm_num) (by norm_num) (by norm_num)
  push_cast at s1 s2 s3 s4 s5 s6 s7 s8 s9 s10 s11 s12 s13 s14 s15 s16 s17 s18 s19
  exact glue (glue (glue (glue (glue (glue (glue (glue (glue (glue (glue (glue (glue (glue
    (glue (glue (glue (glue s1 s2) s3) s4) s5) s6) s7) s8) s9) s10) s11) s12) s13) s14) s15) s16)
    s17) s18) s19

/-- **Part 1.** The dual certificate satisfies `Fhat k ≥ 1 − 1/λ` for every `k > 0`. -/
theorem Fhat_ge_theta (k : ℝ) (hk : 0 < k) : (thetaQ : ℝ) ≤ Fhat shellsR 5 tauR k := by
  by_cases h : k ≤ 256
  · rw [← Ftil_eq_Fhat _ _ _ hk.ne' shells_ne]
    exact Ftil_ge k hk.le h
  · push_neg at h
    have hK : (0:ℝ) < 256 := by norm_num
    have h1 := shellSum_ge_tail hK h.le shellsR shells_pos
    have h2 := ballFT_le (R := 5) hK h.le (by norm_num)
    have h3 : ((thetaQ : ℚ) : ℝ) ≤ ((1 - invSumQ 256 shellsQ - tauQ * (1 / 256 ^ 3 + 5 / 256 ^ 2) : ℚ) : ℝ) := by
      exact_mod_cast tail_ok
    push_cast at h3
    rw [invSum_cast, ← shellsR_eq, ← tauR_eq] at h3
    have hτ := tauR_nonneg
    unfold Fhat
    have : tauR * ballFT 5 k ≤ tauR * (1 / 256 ^ 3 + 5 / 256 ^ 2) := mul_le_mul_of_nonneg_left h2 hτ
    push_cast at h3 ⊢
    linarith

#print axioms Fhat_ge_theta

end LJC
