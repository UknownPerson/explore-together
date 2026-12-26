import LJCeiling.Comp

/-! Bisection on `[96, 112]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_96_112 : chunkOK 96 112 = true := by decide +kernel

end LJC
