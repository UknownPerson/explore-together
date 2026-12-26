import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ11 : check bigQlit 5894125 32768 cutsQ11 = true := by
  decide +kernel

end LJ80
