import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ7 : checkTo bigQlit 4331557 524288 cutsQ7 = true := by
  decide +kernel

end LJ80
