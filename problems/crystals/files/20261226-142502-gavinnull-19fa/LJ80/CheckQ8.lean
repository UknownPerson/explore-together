import LJ80.Cuts

namespace LJ80
open LJ

theorem checkQ8 : checkTo bigQlit 3686005 262144 cutsQ8 = true := by
  decide +kernel

end LJ80
