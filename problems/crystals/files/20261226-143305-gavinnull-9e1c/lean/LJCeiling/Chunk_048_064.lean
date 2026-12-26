import LJCeiling.Comp

/-! Bisection on `[48, 64]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_48_64 : chunkOK 48 64 = true := by decide +kernel

end LJC
