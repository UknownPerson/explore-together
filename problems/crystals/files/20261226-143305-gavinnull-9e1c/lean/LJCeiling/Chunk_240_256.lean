import LJCeiling.Comp

/-! Bisection on `[240, 256]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_240_256 : chunkOK 240 256 = true := by decide +kernel

end LJC
