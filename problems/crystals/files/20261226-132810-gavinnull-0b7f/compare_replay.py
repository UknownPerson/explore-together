"""Compare a g++/x86-64 replay of the author's search.cpp with the saved runs.csv,
row by row, using my own classifier (endpoints.py)."""
import csv
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, ".")
from endpoints import classify  # noqa: E402

a = list(csv.reader(open(sys.argv[1])))
b = list(csv.reader(open(sys.argv[2])))
with Pool(16) as pool:
    ca = pool.map(classify, a, chunksize=50)
    cb = pool.map(classify, b, chunksize=50)
same = sum(x[1] == y[1] for x, y in zip(ca, cb))
cnt = Counter((y[1], y[0] % 2) for y in cb)
de = max(abs(float(x[3]) - float(y[3])) for x, y in zip(a, b))
geo = max(np.max(np.abs(np.array(x[5:], float) - np.array(y[5:], float))) for x, y in zip(a, b))
steps = sum(x[1:3] == y[1:3] for x, y in zip(a, b))
print("rows", len(a), len(b), "same class", same, "same step counts", steps)
print("replay counts", sorted(cnt.items()))
print("max |energy difference| %.2e, max |coordinate difference| %.2e" % (de, geo))
print("replay lowest energy %.15f" % min(float(y[3]) for y in b))
