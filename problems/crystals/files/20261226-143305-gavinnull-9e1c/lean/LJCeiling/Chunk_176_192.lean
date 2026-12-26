import LJCeiling.Comp

/-! Bisection on `[176, 192]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_176_192 : chunkOK 176 192 = true := by decide +kernel

end LJC
