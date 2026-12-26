import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ4 : checkTo bigQlit 42313799 16777216 cutsQ4 = true := by
  decide +kernel

end LJ80
