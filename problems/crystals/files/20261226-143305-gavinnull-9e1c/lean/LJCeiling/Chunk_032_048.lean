import LJCeiling.Comp

/-! Bisection on `[32, 48]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_32_48 : chunkOK 32 48 = true := by decide +kernel

end LJC
