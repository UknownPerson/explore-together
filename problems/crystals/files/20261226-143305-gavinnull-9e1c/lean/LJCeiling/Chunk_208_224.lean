import LJCeiling.Comp

/-! Bisection on `[208, 224]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_208_224 : chunkOK 208 224 = true := by decide +kernel

end LJC
