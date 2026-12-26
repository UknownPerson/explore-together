import LJCeiling.Comp

/-! Bisection on `[16, 32]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_16_32 : chunkOK 16 32 = true := by decide +kernel

end LJC
