import LJStability.Poly

/-! Splitting the positivity test `LJ.check` into segments that can be checked separately. -/

namespace LJ80
open LJ

/-- Test the pieces `[A/C, c₁), [c₁, c₂), …` up to the last cut point, without the final `[cₙ, ∞)`. -/
def checkTo (p : List ℤ) (A C : ℤ) : List (ℤ × ℤ) → Bool
  | [] => true
  | (B, E) :: l => decide (0 < C) && decide (0 < E) && testIv p A C B E && checkTo p B E l

theorem check_append {p : List ℤ} {l2 : List (ℤ × ℤ)} {B E : ℤ} :
    ∀ {l1 : List (ℤ × ℤ)} {A C : ℤ}, checkTo p A C l1 = true → l1.getLast? = some (B, E) →
      check p B E l2 = true → check p A C (l1 ++ l2) = true := by
  intro l1
  induction l1 with
  | nil => intro A C _ h; simp at h
  | cons be l ih =>
    intro A C h1 h2 h3
    obtain ⟨B', E'⟩ := be
    simp only [checkTo, Bool.and_eq_true, decide_eq_true_eq] at h1
    obtain ⟨⟨⟨hC, hE⟩, ht⟩, hr⟩ := h1
    rw [List.cons_append, check]
    simp only [Bool.and_eq_true, decide_eq_true_eq]
    refine ⟨⟨⟨hC, hE⟩, ht⟩, ?_⟩
    cases l with
    | nil =>
      simp only [List.getLast?_singleton, Option.some.injEq, Prod.mk.injEq] at h2
      obtain ⟨rfl, rfl⟩ := h2
      simpa using h3
    | cons c l' =>
      exact ih hr (by simpa [List.getLast?_cons_cons] using h2) h3

end LJ80
