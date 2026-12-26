import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ0 : checkTo bigQlit 0 1 cutsQ0 = true := by
  decide +kernel

end LJ80
