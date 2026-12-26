import LJCeiling.Comp

/-! Bisection on `[160, 176]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_160_176 : chunkOK 160 176 = true := by decide +kernel

end LJC
