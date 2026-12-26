import Mathlib
import LJStability.Stability

/-!
# Definitions for the general two-point weak duality

* `bochner ν x = ∫ cos(2π⟪ξ, x⟫) dν(ξ)` for a finite measure `ν` on `ℝ³`. By Bochner's theorem
  (not formalized here) these are exactly the continuous, even, real positive-definite functions
  (with real coefficients an odd part cancels, so evenness must be imposed separately).
* `damp ν ε x = bochner ν x * exp(−ε‖x‖²)`.
* `shellNum H r = ∫ e^{−‖x‖} H(r x/‖x‖) dx`; divided by `Zw = ∫ e^{−‖x‖} dx` it is the average of
  `H` over the sphere of radius `r` (same realisation of `σ_r` as in `LJC.shellNum`).
* `RestrictedPairing S R τ`: the pairing inequality for the dual measure
  `δ₀ + Σ wᵢ σ_{rᵢ} + (τ/4π) 1{|x|>R} dx`, asserted only for `G` continuous and integrable with
  integrable, nonnegative Fourier transform (the class handled by `LJC.weak_duality`).
-/

open MeasureTheory Real
open scoped RealInnerProductSpace FourierTransform ComplexOrder

namespace LJG

open LJ

noncomputable def bochner (ν : Measure E3) (x : E3) : ℝ := ∫ ξ, cos (2 * π * ⟪ξ, x⟫) ∂ν

noncomputable def damp (ν : Measure E3) (ε : ℝ) (x : E3) : ℝ := bochner ν x * exp (-ε * ‖x‖ ^ 2)

noncomputable def Zw : ℝ := ∫ x : E3, exp (-‖x‖)

noncomputable def shellNum (H : E3 → ℝ) (r : ℝ) : ℝ := ∫ x : E3, exp (-‖x‖) * H (r • (‖x‖⁻¹ • x))

def RestrictedPairing (S : List (ℝ × ℝ)) (R τ : ℝ) : Prop :=
  ∀ G : E3 → ℝ, Continuous G → Integrable G → Integrable (𝓕 (fun x => (G x : ℂ))) →
    (∀ ξ, 0 ≤ 𝓕 (fun x => (G x : ℂ)) ξ) →
    0 ≤ Zw * G 0 + (S.map fun s => s.2 * shellNum G s.1).sum
      + Zw * τ / (4 * π) * ∫ x in (Metric.ball (0:E3) R)ᶜ, G x

end LJG
