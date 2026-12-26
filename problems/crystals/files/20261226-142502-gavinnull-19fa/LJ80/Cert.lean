import LJ80.BigQ
import LJ80.CheckP0
import LJ80.CheckP1
import LJ80.CheckP2
import LJ80.CheckP3
import LJ80.CheckQ0
import LJ80.CheckQ1
import LJ80.CheckQ2
import LJ80.CheckQ3
import LJ80.CheckQ4
import LJ80.CheckQ5
import LJ80.CheckQ6
import LJ80.CheckQ7
import LJ80.CheckQ8
import LJ80.CheckQ9
import LJ80.CheckQ10
import LJ80.CheckQ11

/-! The algebraic half: the segment checks put together. -/

namespace LJ80
open LJ

theorem check_p80 : check pc80 0 1 (cutsP0 ++ (cutsP1 ++ (cutsP2 ++ cutsP3))) = true :=
  check_append checkP0 (by decide) <| check_append checkP1 (by decide) <|
    check_append checkP2 (by decide) checkP3

theorem check_Q80 : check bigQlit 0 1 (cutsQ0 ++ (cutsQ1 ++ (cutsQ2 ++ (cutsQ3 ++ (cutsQ4 ++
    (cutsQ5 ++ (cutsQ6 ++ (cutsQ7 ++ (cutsQ8 ++ (cutsQ9 ++ (cutsQ10 ++ cutsQ11)))))))))))
    = true :=
  check_append checkQ0 (by decide) <| check_append checkQ1 (by decide) <|
    check_append checkQ2 (by decide) <| check_append checkQ3 (by decide) <|
    check_append checkQ4 (by decide) <| check_append checkQ5 (by decide) <|
    check_append checkQ6 (by decide) <| check_append checkQ7 (by decide) <|
    check_append checkQ8 (by decide) <| check_append checkQ9 (by decide) <|
    check_append checkQ10 (by decide) checkQ11

theorem p_nonneg80 {x : ℝ} (hx : 0 ≤ x) : 0 ≤ ev pc80 x :=
  check_sound check_p80 (by simpa using hx)

theorem Q_nonneg80 {x : ℝ} (hx : 0 ≤ x) : 0 ≤ ev bigQ80 x := by
  rw [bigQ80_eq]
  exact check_sound check_Q80 (by simpa using hx)

end LJ80
