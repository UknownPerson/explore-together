import LJCeiling.Comp

/-! Bisection on `[64, 80]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_64_80 : chunkOK 64 80 = true := by decide +kernel

end LJC
