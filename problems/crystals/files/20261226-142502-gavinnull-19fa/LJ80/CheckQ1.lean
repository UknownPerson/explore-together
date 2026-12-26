import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ1 : checkTo bigQlit 171209645 268435456 cutsQ1 = true := by
  decide +kernel

end LJ80
