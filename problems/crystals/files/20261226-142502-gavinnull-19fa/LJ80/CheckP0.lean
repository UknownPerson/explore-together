import LJ80.Cuts

namespace LJ80
open LJ

theorem checkP0 : checkTo pc80 0 1 cutsP0 = true := by
  decide +kernel

end LJ80
