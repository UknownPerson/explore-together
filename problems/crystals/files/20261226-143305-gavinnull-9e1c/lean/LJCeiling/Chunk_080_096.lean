import LJCeiling.Comp

/-! Bisection on `[80, 96]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_80_96 : chunkOK 80 96 = true := by decide +kernel

end LJC
