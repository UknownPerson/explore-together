"""Positive control for dp.cpp: compare with exhaustive enumeration on random small instances."""
import itertools, random, subprocess

random.seed(12345)
bad = 0
for trial in range(200):
    nb = random.randint(1, 3)
    atoms = []
    v = 0.0
    for b in range(nb):
        for _ in range(random.randint(3, 11)):
            v += random.random()
            atoms.append((b, random.randint(0, 3), random.randint(0, 3), random.randint(0, 2), v))
        # ensure some F in each bin
        atoms[-1] = (b, atoms[-1][1] + 2, atoms[-1][2], atoms[-1][3], atoms[-1][4])
    k = random.randint(1, 4)
    with open("t.txt", "w") as fh:
        for a in atoms:
            fh.write("%d %d %d %d %r\n" % a)
    out = subprocess.run(["./dp", "t.txt", str(k)], capture_output=True, text=True).stdout
    # brute force
    tot, feas = 0.0, True
    for b in range(nb):
        A = [a for a in atoms if a[0] == b]
        n = len(A)
        best = None
        for m in range(1 << (n - 1)):
            cuts = [0] + [i + 1 for i in range(n - 1) if m >> i & 1] + [n]
            val, ok = 0.0, True
            for i, j in zip(cuts[:-1], cuts[1:]):
                Fs = sum(a[1] for a in A[i:j]); Us = sum(a[2] for a in A[i:j]); Ss = sum(a[3] for a in A[i:j])
                if Fs < k:
                    ok = False; break
                val += Us * Ss / Fs
            if ok and (best is None or val > best):
                best = val
        if best is None:
            feas = False; break
        tot += best
    if not feas:
        if "infeasible" not in out:
            bad += 1; print("mismatch infeasible", trial, out)
        continue
    got = float(out.strip().split("\n")[-1].split("extra=")[1].split()[0])
    if abs(got - tot) > 1e-6:
        bad += 1; print("mismatch", trial, got, tot)
print("dp brute-force mismatches:", bad, "of 200")
