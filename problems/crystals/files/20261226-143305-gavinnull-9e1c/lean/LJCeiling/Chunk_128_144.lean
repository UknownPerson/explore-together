import LJCeiling.Comp

/-! Bisection on `[128, 144]`, evaluated by the kernel. -/

namespace LJC

theorem chunk_128_144 : chunkOK 128 144 = true := by decide +kernel

end LJC
