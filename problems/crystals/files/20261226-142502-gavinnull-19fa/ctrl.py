"""Find segment controls: dropping the first cut of a segment must make Lean's test fail (python3 ctrl.py lower.json)."""
import json, math, sys
from fractions import Fraction as F
import gen

z = json.load(open(sys.argv[1]))
p = [F(x) for x in z["p"]]
den = math.lcm(*(x.denominator for x in p))
pc = [int(x * den) for x in p]
qc = [0, 0] + pc
bigQ = gen.add(gen.smul(den, gen.mul([1, 0, 0, -128], gen.pw([1, 1], len(qc) + 1))),
               gen.smul(-4096, gen.mul([0] * 6 + [1], gen.sumG_rec(qc, 0))))
cp, cq = gen.cuts(pc), gen.cuts(bigQ)
for name, poly, c in (("P", pc, cp), ("Q", bigQ, cq)):
    a = F(0)
    for i in range(len(c) - 1):
        ok = gen.testIv(poly, a.numerator, a.denominator, c[i + 1].numerator, c[i + 1].denominator)
        print(name, i, "start", a, "skip", c[i], "->", c[i + 1], "passes" if ok else "FAILS")
        a = c[i]
