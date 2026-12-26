import LJCeiling.Energy
import LJCeiling.Analytic

/-!
# The two-point LP ceiling for the 3D Lennard-Jones potential

`V(r) = r⁻¹² − 2 r⁻⁶` (`LJ.V` of Pérez-Sánchez's `lennard-jones-stability-lean`).
For every continuous integrable `H : ℝ³ → ℝ` whose Fourier transform is integrable, real and
nonnegative, and with `H(x) ≤ V(|x|)` for `x ≠ 0`, the two-point lower bound `−H(0)/2`
is at most `−8.878496067952`.

The dual measure is the certificate `dual-R5.json` (record crystal-two-point-limit) scaled as in
record crystal-dual-rescale: weights `λ wᵢ`, radii `c rᵢ`, exterior radius `5c`, density
`λ τ / c³`, with `λ = 1.00326016176` and `c⁶ = A₁₂ / A₆`.
-/

open Real MeasureTheory
open scoped FourierTransform ComplexOrder

namespace LJC

noncomputable def A6 : ℝ := powSum 6 shellsR + tauR / (3 * 5 ^ 3)
noncomputable def A12 : ℝ := powSum 12 shellsR + tauR / (9 * 5 ^ 9)

lemma A6_eq : A6 = (A6Q : ℝ) := by
  rw [A6, A6Q, shellsR_eq, tauR_eq, ← powSum_cast]; push_cast; ring

lemma A12_eq : A12 = (A12Q : ℝ) := by
  rw [A12, A12Q, shellsR_eq, tauR_eq, ← powSum_cast]; push_cast; ring

/-- **The two-point ceiling.** -/
theorem two_point_ceiling (H : LJ.E3 → ℝ) (hc : Continuous H) (hi : Integrable H)
    (hFi : Integrable (𝓕 (fun x => (H x : ℂ))))
    (hpos : ∀ ξ, 0 ≤ 𝓕 (fun x => (H x : ℂ)) ξ)
    (hle : ∀ x : LJ.E3, x ≠ 0 → H x ≤ LJ.V ‖x‖) :
    -H 0 / 2 ≤ -(8878496067952 / 10 ^ 12 : ℝ) := by
  have hA6 : 0 < A6 := by rw [A6_eq]; exact_mod_cast A_pos.1
  have hA12 : 0 < A12 := by rw [A12_eq]; exact_mod_cast A_pos.2
  have hlam : (0:ℝ) < lamQ := by unfold lamQ; norm_num
  set lam : ℝ := (lamQ : ℝ) with hlamdef
  set c : ℝ := (A12 / A6) ^ ((1:ℝ) / 6) with hcdef
  have hc0 : 0 < c := Real.rpow_pos_of_pos (div_pos hA12 hA6) _
  have hc6 : c ^ 6 = A12 / A6 := by
    rw [hcdef, ← Real.rpow_natCast, ← Real.rpow_mul (div_pos hA12 hA6).le]
    norm_num
  -- the scaled certificate is feasible
  have hS : ∀ s ∈ scaleL c lam shellsR, 0 < s.1 ∧ 0 ≤ s.2 := by
    intro s hs
    simp only [scaleL, List.mem_map] at hs
    obtain ⟨t, ht, rfl⟩ := hs
    obtain ⟨h1, h2⟩ := shells_pos t ht
    exact ⟨mul_pos hc0 h1, mul_nonneg hlam.le h2⟩
  have hF : ∀ k : ℝ, 0 < k → 0 ≤ Fhat (scaleL c lam shellsR) (c * 5) (lam * tauR / c ^ 3) k := by
    intro k hk
    rw [Fhat_scale c lam 5 tauR k hc0.ne']
    have h := Fhat_ge_theta (c * k) (mul_pos hc0 hk)
    have ht : (thetaQ : ℝ) = 1 - 1 / lam := by
      rw [hlamdef]; unfold thetaQ; push_cast; ring
    rw [ht] at h
    have : lam * (1 - 1 / lam - 1) = -1 := by field_simp; ring
    nlinarith
  have hw := weak_duality H hc hi hFi hpos hle (scaleL c lam shellsR) hS (c * 5)
    (lam * tauR / c ^ 3) (by positivity) (by have := tauR_nonneg; positivity) hF
  -- its energy is `−λ A₆² / A₁₂`
  rw [energy_scale c lam hc0.ne'] at hw
  have hE : lam * (powSum 12 shellsR / c ^ 12 - 2 * (powSum 6 shellsR / c ^ 6))
      + lam * tauR / c ^ 3 * (1 / (9 * (c * 5) ^ 9) - 2 / (3 * (c * 5) ^ 3))
      = lam * (A12 / c ^ 12 - 2 * (A6 / c ^ 6)) := by
    rw [A6, A12]; field_simp; ring
  have h12 : c ^ 12 = (A12 / A6) ^ 2 := by rw [← hc6]; ring
  have hE2 : lam * (A12 / c ^ 12 - 2 * (A6 / c ^ 6)) = -(lam * A6 ^ 2 / A12) := by
    rw [h12, hc6]; field_simp; ring
  have hval : ((8878496067952 / 10 ^ 12 : ℚ) : ℝ) ≤ ((lamQ * A6Q ^ 2 / (2 * A12Q) : ℚ) : ℝ) := by
    exact_mod_cast ceiling_value
  push_cast at hval
  rw [← A6_eq, ← A12_eq] at hval
  have : lam * A6 ^ 2 / A12 = 2 * (lam * A6 ^ 2 / (2 * A12)) := by field_simp
  linarith

end LJC

#print axioms LJC.Fhat_ge_theta
#print axioms LJC.weak_duality
#print axioms LJC.two_point_ceiling
