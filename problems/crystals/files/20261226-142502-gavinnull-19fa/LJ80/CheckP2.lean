import LJ80.Cuts

namespace LJ80
open LJ

theorem checkP2 : checkTo pc80 36223743 524288 cutsP2 = true := by
  decide +kernel

end LJ80
