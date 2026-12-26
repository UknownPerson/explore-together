import LJCeiling.Comp

/-! Bisection on `[224, 240]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_224_240 : chunkOK 224 240 = true := by decide +kernel

end LJC
