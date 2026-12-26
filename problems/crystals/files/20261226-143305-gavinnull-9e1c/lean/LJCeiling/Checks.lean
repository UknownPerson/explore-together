import LJCeiling.Sound

/-!
# Finite checks on the certificate data (kernel evaluation)

The curvature bound, the ordering of the radii, the tail, and the constants `λ`, `θ = 1 − 1/λ`.
-/

namespace LJC

def shellsQ : List (ℚ × ℚ) := cert.map fun c => ((c.1 : ℚ) / 100, (c.2.1 : ℚ) / c.2.2.1)

def gqQ (R τ C u : ℚ) : ℚ := C - τ * (R ^ 2 - u ^ 2) / 4

def csumQ : List (ℚ × ℚ) → ℚ
  | [] => 0
  | s :: l => s.2 / (2 * s.1) + csumQ l

def MfunQ (R τ : ℚ) : ℚ → List (ℚ × ℚ) → ℚ
  | p, [] => max |gqQ R τ 0 p| |gqQ R τ 0 R| * (R ^ 3 - p ^ 3) / 3
  | p, s :: l => max |gqQ R τ (csumQ (s :: l)) p| |gqQ R τ (csumQ (s :: l)) s.1|
      * (s.1 ^ 3 - p ^ 3) / 3 + MfunQ R τ s.1 l

def sortedQ (R : ℚ) : ℚ → List (ℚ × ℚ) → Bool
  | p, [] => decide (p ≤ R)
  | p, s :: l => decide (p ≤ s.1) && sortedQ R s.1 l

def invSumQ (K : ℚ) : List (ℚ × ℚ) → ℚ
  | [] => 0
  | s :: l => s.2 / (K * s.1) + invSumQ K l


theorem M_ok : 2 * MfunQ 5 tauQ 0 shellsQ ≤ Mbound := by decide +kernel
theorem sorted_ok : sortedQ 5 0 shellsQ = true := by decide +kernel
theorem tail_ok : thetaQ ≤ 1 - invSumQ 256 shellsQ - tauQ * (1 / 256 ^ 3 + 5 / 256 ^ 2) := by
  decide +kernel

/-! ## Casts -/

noncomputable def castL (l : List (ℚ × ℚ)) : List (ℝ × ℝ) := l.map fun s => ((s.1 : ℝ), (s.2 : ℝ))

lemma csum_cast (l : List (ℚ × ℚ)) : (csumQ l : ℝ) = csum (castL l) := by
  induction l with
  | nil => simp [csumQ, csum, castL]
  | cons s l ih =>
    simp only [csumQ, csum, castL, List.map_cons] at ih ⊢
    push_cast; rw [ih]

lemma gq_cast (R τ C u : ℚ) : (gqQ R τ C u : ℝ) = gq R τ C u := by
  simp [gqQ, gq]

lemma Mfun_cast (R τ : ℚ) (l : List (ℚ × ℚ)) : ∀ p : ℚ,
    (MfunQ R τ p l : ℝ) = Mfun R τ p (castL l) := by
  induction l with
  | nil => intro p; simp only [MfunQ, Mfun, castL, List.map_nil]; push_cast; simp [gq_cast]
  | cons s l ih =>
    intro p
    have h := ih s.1
    simp only [MfunQ, Mfun, castL, List.map_cons] at h ⊢
    push_cast
    rw [h, gq_cast, gq_cast, csum_cast]
    rfl

lemma sorted_cast (R : ℚ) (l : List (ℚ × ℚ)) : ∀ p : ℚ, sortedQ R p l = true →
    SortedFrom R p (castL l) := by
  induction l with
  | nil =>
    intro p h
    simp only [sortedQ, decide_eq_true_eq] at h
    simp only [castL, List.map_nil, SortedFrom]
    exact_mod_cast h
  | cons s l ih =>
    intro p h
    simp only [sortedQ, Bool.and_eq_true, decide_eq_true_eq] at h
    simp only [castL, List.map_cons, SortedFrom]
    exact ⟨by exact_mod_cast h.1, ih s.1 h.2⟩

lemma invSum_cast (K : ℚ) (l : List (ℚ × ℚ)) : (invSumQ K l : ℝ) = invSum K (castL l) := by
  induction l with
  | nil => simp [invSumQ, invSum, castL]
  | cons s l ih =>
    simp only [invSumQ, invSum, castL, List.map_cons] at ih ⊢
    push_cast; rw [ih]

lemma shellsR_eq : shellsR = castL shellsQ := by
  simp only [shellsR, rowsR, castL, shellsQ, List.map_map]
  congr 1; funext c; simp

lemma tauR_eq : tauR = (tauQ : ℝ) := by simp [tauR, tauQ]


end LJC
