import Mathlib

/-!
# Definitions for the two-point ceiling

`Fhat S R τ k` is the radial Fourier transform of the measure
`δ₀ + Σ wᵢ σ_{rᵢ} − (τ/4π) 1{|x|<R} dx` on `ℝ³`, where `S` lists the pairs `(rᵢ, wᵢ)` and
`σ_r` is the uniform probability measure on the sphere of radius `r`:
`Fhat k = 1 + Σ wᵢ sin(k rᵢ)/(k rᵢ) − τ (sin kR − kR cos kR)/k³` for `k > 0`.
-/

open Real

namespace LJC

/-- `(sin kR − kR cos kR)/k³`, i.e. `(1/4π) ∫_{|x|<R} cos(k x₀) dx` for `k ≠ 0`. -/
noncomputable def ballFT (R k : ℝ) : ℝ := (sin (k * R) - k * R * cos (k * R)) / k ^ 3

/-- `Σ wᵢ sin(k rᵢ)/(k rᵢ)` over the list of pairs `(rᵢ, wᵢ)`. -/
noncomputable def shellSum (k : ℝ) : List (ℝ × ℝ) → ℝ
  | [] => 0
  | p :: l => p.2 * (sin (k * p.1) / (k * p.1)) + shellSum k l

/-- Radial Fourier transform of the dual measure (valid for `k > 0`). -/
noncomputable def Fhat (S : List (ℝ × ℝ)) (R τ k : ℝ) : ℝ := 1 + shellSum k S - τ * ballFT R k

end LJC
