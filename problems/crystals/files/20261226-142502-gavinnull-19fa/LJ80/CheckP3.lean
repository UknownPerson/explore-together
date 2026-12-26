import LJ80.Cuts

namespace LJ80
open LJ

theorem checkP3 : check pc80 14111425 131072 cutsP3 = true := by
  decide +kernel

end LJ80
