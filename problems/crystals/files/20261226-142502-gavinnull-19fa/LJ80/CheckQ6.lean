import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ6 : checkTo bigQlit 11263683 2097152 cutsQ6 = true := by
  decide +kernel

end LJ80
