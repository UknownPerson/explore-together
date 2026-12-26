import LJCeiling.Comp

/-! Bisection on `[4, 8]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_4_8 : chunkOK 4 8 = true := by decide +kernel

end LJC
