import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ3 : checkTo bigQlit 17100543 8388608 cutsQ3 = true := by
  decide +kernel

end LJ80
