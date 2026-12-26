import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ5 : checkTo bigQlit 7639249 2097152 cutsQ5 = true := by
  decide +kernel

end LJ80
