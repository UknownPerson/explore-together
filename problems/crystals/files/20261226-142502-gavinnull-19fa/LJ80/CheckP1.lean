import LJ80.Cuts

namespace LJ80
open LJ

theorem checkP1 : checkTo pc80 369244867 8388608 cutsP1 = true := by
  decide +kernel

end LJ80
