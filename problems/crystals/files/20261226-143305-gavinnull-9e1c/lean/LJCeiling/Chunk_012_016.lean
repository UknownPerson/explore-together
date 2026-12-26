import LJCeiling.Comp

/-! Bisection on `[12, 16]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_12_16 : chunkOK 12 16 = true := by decide +kernel

end LJC
