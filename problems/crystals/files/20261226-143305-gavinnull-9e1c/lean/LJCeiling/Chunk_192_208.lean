import LJCeiling.Comp

/-! Bisection on `[192, 208]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_192_208 : chunkOK 192 208 = true := by decide +kernel

end LJC
