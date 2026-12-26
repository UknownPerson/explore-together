"""Emit LJCeiling/Data.lean from dual-R5.json (crystal-two-point-limit, GavinNull, CC BY 4.0).
Usage: python gen_data.py dual-R5.json Data.lean"""
from fractions import Fraction as Fr
import json, sys, io

Q = 2 ** 128
d = json.load(open(sys.argv[1], encoding='utf-8'))
sys.stdout = io.open(sys.argv[2], 'w', encoding='utf-8', newline='\n')
R, tau = Fr(d['R']), Fr(d['tau'])
assert R == 5
rows = []
for r, w in sorted((Fr(r), Fr(w)) for r, w in d['shells']):
    n = r * 100
    assert n.denominator == 1
    n = int(n)
    A = (Q * 100 * w.numerator) // (w.denominator * n)
    rows.append(f"({n}, {w.numerator}, {w.denominator}, {A})")
print("/-! (No imports: only the Lean core is needed.) -/\n")
print("/-! Dual certificate `dual-R5.json` of record crystal-two-point-limit (GavinNull, CC BY 4.0).")
print("Each row is `(n, wn, wd, A)`: radius `n/100`, weight `wn/wd`, and `A = ⌊Q·w/r⌋`. -/\n")
print("namespace LJC\n")
print("def cert : List (Nat × Nat × Nat × Nat) := [")
print(",\n".join("  " + x for x in rows) + "]\n")
print(f"def tauN : Nat := {tau.numerator}")
print(f"def tauD : Nat := {tau.denominator}\n")
print("end LJC")
