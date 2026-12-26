import LJ80.Cuts

/-! Controls: the kernel test is not vacuous. Dropping the first cut point of a segment
makes the positivity test of the first (now longer) piece fail. -/

namespace LJ80
open LJ

theorem control_P : checkTo pc80 0 1 cutsP0.tail = false := by decide +kernel

theorem control_Q : checkTo bigQlit 0 1 cutsQ0.tail = false := by decide +kernel

end LJ80
