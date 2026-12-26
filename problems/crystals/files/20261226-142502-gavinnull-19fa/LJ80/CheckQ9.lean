import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ9 : checkTo bigQlit 2540757 131072 cutsQ9 = true := by
  decide +kernel

end LJ80
