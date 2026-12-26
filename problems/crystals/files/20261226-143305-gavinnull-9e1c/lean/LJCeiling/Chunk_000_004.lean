import LJCeiling.Comp

/-! Bisection on `[0, 4]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_0_4 : chunkOK 0 4 = true := by decide +kernel

end LJC
