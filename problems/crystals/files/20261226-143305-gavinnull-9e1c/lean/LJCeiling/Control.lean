import LJCeiling.Comp

/-!
# Negative control for the kernel check

With `λ' = 1.00326016177` (one unit larger in the eleventh decimal) the true minimum of
`Fhat − (1 − 1/λ')` near `k ≈ 60.0966` is negative, so any sound check must reject `[60, 61]`.
The same bisection, evaluated by the kernel, does reject it.
-/

namespace LJC

def lamBad : Rat := 100326016177 / 100000000000

theorem control_reject :
    cover (1 - 1 / lamBad) Mbound 40 60 61 (lowerAt 60) (lowerAt 61) = false := by
  decide +kernel

end LJC
