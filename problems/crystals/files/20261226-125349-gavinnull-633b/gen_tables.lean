/- Generator of the tables D, kL, T pasted into LJWitness.lean (not needed for checking:
   every table is re-verified there).  Run after the definitions, e.g.
   cat LJWitness.lean gen_tables.lean > g.lean && lean g.lean -/
open LJWitness

/-- D = lcm(1000, denominators of λ_q); table k_q = D λ_q; packed table T of
G_q = ⌊10^30 W_q⌋ + 1 in 128-bit fields with offset 2^127 -/
def genTable (Q L : Nat) (d0 h : Rat) : String :=
  let ms := mults Q L
  let D := (ms.map fun qm => (lam ms d0 h qm.1).den).foldl Nat.lcm 1000
  let kL := ms.reverse.map fun qm => (qm.1, ((D : Rat) * lam ms d0 h qm.1).num)
  let G := kL.map fun e => (e.1, (Wq kL D e.1 * (10 ^ 30 : Rat)).num / (Wq kL D e.1 * (10 ^ 30 : Rat)).den + 1)
  let T := G.foldl (fun t e => t + (e.2 + 2 ^ 127).toNat * 2 ^ (128 * e.1)) 0
  s!"D = {D}\nkL = {kL}\nT = {T}\n"

#eval IO.println (genTable 15 5 (972/1000) (21/1000))
#eval IO.println (genTable 220 20 (981/1000) (13/1000))
#eval IO.println (genTable 220 20 (970/1000) (23/1000))
