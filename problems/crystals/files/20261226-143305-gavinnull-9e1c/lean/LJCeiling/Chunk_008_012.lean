import LJCeiling.Comp

/-! Bisection on `[8, 12]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_8_12 : chunkOK 8 12 = true := by decide +kernel

end LJC
