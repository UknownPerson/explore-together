import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ10 : checkTo bigQlit 5827583 131072 cutsQ10 = true := by
  decide +kernel

end LJ80
