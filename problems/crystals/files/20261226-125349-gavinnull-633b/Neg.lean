/-
Negative controls.  Append to the part of LJWitness.lean that ends with the witness-1
`#print axioms` lines; each of the three theorems below must be rejected.
-/
namespace LJWitness

/-- spacing threshold 0.97201 instead of 0.972: 2 (D1 · 0.97201)² = 2 · 583206² -/
theorem neg_pairs :
    allPairs (fun x y => decide ((680258476872 : Int) ≤ nrm (sub3 x y))) ((labels 15 5).map (pt kL1)) = true := by
  decide +kernel

/-- energy bound tightened to -8.6226 -/
theorem neg_energy : halfS 15 5 kL1 D1 < -86226/10000 := by decide +kernel

/-- k_1 = 595801 instead of 595800 -/
theorem neg_table :
    ((1, 595801) :: kL1.drop 1).all
      (fun e => decide ((e.2 : Rat) = (D1 : Rat) * lam (mults 15 5) (972/1000) (21/1000) e.1)) = true := by
  decide +kernel

end LJWitness
