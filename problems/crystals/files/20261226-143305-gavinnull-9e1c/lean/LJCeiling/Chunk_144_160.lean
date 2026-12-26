import LJCeiling.Comp

/-! Bisection on `[144, 160]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_144_160 : chunkOK 144 160 = true := by decide +kernel

end LJC
