import LJ80.Data

/-! The constant: `H(0) / (8π den80) = orig qc80 0 / (2 den80) ≤ 9.131675567`. -/

namespace LJ80
open LJ

theorem den80_pos : 0 < den80 := by decide +kernel

theorem orig_le80 : 1000000000 * orig qc80 0 ≤ 2 * 9131675567 * den80 := by decide +kernel

/-- Control: the same test must reject a slightly smaller constant. -/
theorem orig_control80 : ¬ 1000000000 * orig qc80 0 ≤ 2 * 9131675566 * den80 := by decide +kernel

end LJ80
