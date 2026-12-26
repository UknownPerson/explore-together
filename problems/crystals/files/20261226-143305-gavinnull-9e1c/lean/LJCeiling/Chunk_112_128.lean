import LJCeiling.Comp

/-! Bisection on `[112, 128]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_112_128 : chunkOK 112 128 = true := by decide +kernel

end LJC
