import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ2 : checkTo bigQlit 47298393 33554432 cutsQ2 = true := by
  decide +kernel

end LJ80
