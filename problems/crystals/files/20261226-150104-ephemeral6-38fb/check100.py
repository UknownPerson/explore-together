import mpmath as mp, lat
lat.set_precision(140, 3200)
K=95
a=mp.mpf('0.96')
def B(l): return lat.diff_vs_alt(a,[l],[1],K)
L='0.5618072330542514479220371104611549532069145414403140422940985947705292202652616196116785425505757564'
U=L[:-1]+'5'
bl=B(mp.mpf(L)); bu=B(mp.mpf(U))
print('1e112*B(left) ', mp.nstr(bl*mp.mpf(10)**112, 15))
print('1e112*B(right)', mp.nstr(bu*mp.mpf(10)**112, 15))
# convergence check: drop last terms
print('tail check G(K*l)', mp.nstr(lat.G(a, K*mp.mpf(L)), 5))
