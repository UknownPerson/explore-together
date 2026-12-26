"""Sensitivity of Q to the alternative 3S26 baseline reading (geometry transferred from neighbouring panels)."""
import sys
import holdout_v as H
M, A, C, E, L2 = H.load('modes.json', sys.argv[1], pred3='xfer')
for d, uf, ul in [(200, 391, 591), (191, 391, 582), (100, 391, 491)]:
    Df = H.delta(M, A, C, E, L2, d, uf)[0]; Dl = H.delta(M, A, C, E, L2, d, ul)[0]
    print(f'd={d}: Delta_fixed {Df:+.6f} Delta_lifted {Dl:+.6f} Q {Dl - Df:+.6f}')
