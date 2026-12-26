"""Recompute Tables 7, 8, 9 of Friedlingstein et al. (2025), Global Carbon Budget 2024,
ESSD 17, 965-1039, from the GCB 2024 data spreadsheets (ICOS, doi:10.18160/GCP-2024).

Usage: python recompute_gcb2024.py GLOBAL.xlsx NATIONAL.xlsx
  GLOBAL.xlsx   = Global_Carbon_Budget_2024 (ICOS object 3ouh1IWooae1ZhCym8El-C35, v1.1)
  NATIONAL.xlsx = National_Fossil_Carbon_Emissions_2024 (ICOS object XDMRHSIoybcj5UAnRE9Y62pn, v1.01)
Requires numpy and openpyxl.
"""
import sys
import numpy as np
import openpyxl


def sheet_table(wb, name, header_first_cell):
    rows = list(wb[name].iter_rows(values_only=True))
    h = next(i for i, r in enumerate(rows) if r[0] == header_first_cell)
    cols = [c for c in rows[h] if c is not None]
    data = {}
    for r in rows[h + 1:]:
        if isinstance(r[0], (int, float)):
            data[int(r[0])] = [np.nan if v is None else float(v) for v in r[1:len(cols)]]
    return cols[1:], data


def r1(x):  # round half away from zero to 0.1, as a display helper
    return float(np.sign(x) * np.floor(abs(x) * 10 + 0.5) / 10)


def r5(x):
    return float(np.sign(x) * np.floor(abs(x) / 5 + 0.5) * 5)


gwb = openpyxl.load_workbook(sys.argv[1], data_only=True)
cols, g = sheet_table(gwb, "Global Carbon Budget", "Year")
print("Global sheet columns:", cols)
FOS, LUC, ATM, OCE, LND, CARB, BIM = range(7)
years = np.array(sorted(g))
A = np.array([g[y] for y in years])


def comp(sel):
    a = A[sel]
    efos = a[:, FOS] - a[:, CARB]          # Table 7: "Fossil CO2 emissions include cement carbonation"
    d = dict(EFOS=efos, ELUC=a[:, LUC], TOT=efos + a[:, LUC], GATM=a[:, ATM],
             SOCEAN=a[:, OCE], SLAND=a[:, LND])
    d["BIM"] = d["TOT"] - d["GATM"] - d["SOCEAN"] - d["SLAND"]
    d["BIM_file"] = a[:, BIM]
    return d


# ---- Table 7 (published values transcribed from essd-17-965-2025-t07.xlsx) ----
T7 = {
    "1960s": dict(EFOS=3.0, ELUC=1.6, TOT=4.6, GATM=1.7, SOCEAN=1.2, SLAND=1.2, BIM=0.5),
    "1970s": dict(EFOS=4.7, ELUC=1.4, TOT=6.1, GATM=2.8, SOCEAN=1.5, SLAND=2.0, BIM=-0.1),
    "1980s": dict(EFOS=5.5, ELUC=1.4, TOT=6.9, GATM=3.4, SOCEAN=1.9, SLAND=1.8, BIM=-0.2),
    "1990s": dict(EFOS=6.4, ELUC=1.6, TOT=7.9, GATM=3.1, SOCEAN=2.1, SLAND=2.5, BIM=0.1),
    "2000s": dict(EFOS=7.8, ELUC=1.4, TOT=9.2, GATM=4.0, SOCEAN=2.3, SLAND=2.8, BIM=0.0),
    "2014-2023": dict(EFOS=9.7, ELUC=1.1, TOT=10.8, GATM=5.2, SOCEAN=2.9, SLAND=3.2, BIM=-0.4),
    "2023": dict(EFOS=10.1, ELUC=1.0, TOT=11.1, GATM=5.9, SOCEAN=2.9, SLAND=2.3, BIM=0.0),
}
PER = {"1960s": (1960, 1969), "1970s": (1970, 1979), "1980s": (1980, 1989), "1990s": (1990, 1999),
       "2000s": (2000, 2009), "2014-2023": (2014, 2023), "2023": (2023, 2023)}
print("\n== Table 7: decadal means (GtC/yr); recomputed unrounded / rounded / published ==")
n_cells = n_match = 0
for p, (y0, y1) in PER.items():
    d = comp((years >= y0) & (years <= y1))
    line = []
    for k, pub in T7[p].items():
        m = float(np.mean(d[k]))
        ok = abs(r1(m) - pub) < 1e-9
        n_cells += 1
        n_match += ok
        line.append(f"{k}={m:.3f}->{r1(m):.1f} vs {pub:.1f}{'' if ok else ' <-- DIFF'}")
    chk = float(np.max(np.abs(d['BIM'] - d['BIM_file'])))
    print(f"{p:10s} " + "; ".join(line) + f"  [max|BIM-BIM_file|={chk:.1e}]")
print(f"Table 7 cells matching after rounding to 0.1: {n_match}/{n_cells}")
# negative control: EFOS taken WITHOUT subtracting the carbonation sink
bad = sum(abs(r1(float(np.mean(A[(years >= y0) & (years <= y1), FOS]))) - T7[p]["EFOS"]) < 1e-9
          for p, (y0, y1) in PER.items())
print(f"Negative control (EFOS not net of carbonation): EFOS cells matching {bad}/7")

# ---- Table 8: cumulative (Historical Budget sheet, 1750-2023) ----
hcols, h = sheet_table(gwb, "Historical Budget", "Year")
print("\nHistorical sheet columns:", hcols)
hy = np.array(sorted(h))
H = np.nan_to_num(np.array([h[y] for y in hy]))
T8 = {(1750, 2023): dict(EFOS=490, ELUC=255, TOT=745, GATM=305, SOCEAN=195, SLAND=245, BIM=0),
      (1850, 2014): dict(EFOS=400, ELUC=215, TOT=615, GATM=235, SOCEAN=160, SLAND=190, BIM=30),
      (1850, 2023): dict(EFOS=490, ELUC=225, TOT=710, GATM=285, SOCEAN=185, SLAND=220, BIM=25),
      (1960, 2023): dict(EFOS=410, ELUC=90, TOT=500, GATM=220, SOCEAN=130, SLAND=150, BIM=0)}
print("== Table 8: cumulative (GtC); recomputed unrounded / rounded to 5 / published ==")
n8 = m8 = 0
for (y0, y1), pub in T8.items():
    s = H[(hy >= y0) & (hy <= y1)].sum(axis=0)
    rec = dict(EFOS=s[FOS] - s[CARB], ELUC=s[LUC], GATM=s[ATM], SOCEAN=s[OCE], SLAND=s[LND])
    rec["TOT"] = rec["EFOS"] + rec["ELUC"]
    rec["BIM"] = rec["TOT"] - rec["GATM"] - rec["SOCEAN"] - rec["SLAND"]
    line = []
    for k, v in pub.items():
        ok = abs(r5(rec[k]) - v) < 1e-9
        n8 += 1
        m8 += ok
        line.append(f"{k}={rec[k]:.1f}->{r5(rec[k]):.0f} vs {v}{'' if ok else ' <-- DIFF'}")
    print(f"{y0}-{y1} " + "; ".join(line))
print(f"Table 8 cells matching after rounding to 5: {m8}/{n8}")
# Note: supplement Sect. S.2.1 adds 30 +/- 20 GtC of ELUC for 1750-1850 to the 1750-2023 column;
# adding 30 to the printed ELUC, TOT and BIM of that column gives 255, 745 and 0 after rounding.
print("First year with a land-use change value in the Historical sheet:",
      int(hy[np.argmax(~np.isnan(np.array([h[y][LUC] for y in hy])))]))
# 1850-2024 column: 1850-2023 sums plus the rounded 2024 projections of Table 7 (approximate check)
P24 = dict(EFOS=10.2, ELUC=1.2, TOT=11.4, GATM=6.1, SOCEAN=3.0, SLAND=3.2, BIM=-0.9)
PUB = dict(EFOS=500, ELUC=225, TOT=725, GATM=290, SOCEAN=185, SLAND=225, BIM=20)
s = H[(hy >= 1850) & (hy <= 2023)].sum(axis=0)
rec = dict(EFOS=s[FOS] - s[CARB], ELUC=s[LUC], GATM=s[ATM], SOCEAN=s[OCE], SLAND=s[LND])
rec["TOT"] = rec["EFOS"] + rec["ELUC"]
rec["BIM"] = rec["TOT"] - rec["GATM"] - rec["SOCEAN"] - rec["SLAND"]
print("1850-2024 (approx., + rounded 2024 projection): " + "; ".join(
    f"{k}={rec[k] + P24[k]:.1f}->{r5(rec[k] + P24[k]):.0f} vs {PUB[k]}" for k in PUB))

# ---- Table 9 and text growth rates ----
nwb = openpyxl.load_workbook(sys.argv[2], data_only=True, read_only=True)
rows = list(nwb["Territorial Emissions"].iter_rows(values_only=True))
hi = next(i for i, r in enumerate(rows) if r[0] is None and r[1] == "Afghanistan")
names = list(rows[hi])
nat = {}
for r in rows[hi + 1:]:
    if isinstance(r[0], (int, float)):
        nat[int(r[0])] = r
col = {n: j for j, n in enumerate(names) if n}


def series(name, y0, y1):
    return np.array([float(nat[y][col[name]]) for y in range(y0, y1 + 1)])


def gfos(y0, y1, with_carb=True):  # GtC -> MtC
    return np.array([(g[y][FOS] - (g[y][CARB] if with_carb else 0.0)) * 1000 for y in range(y0, y1 + 1)])


print("\nWorld (national file) 2023 = %.1f MtC; global sheet fossil excl. carb = %.1f, minus carb = %.1f"
      % (series("World", 2023, 2023)[0], g[2023][FOS] * 1000, (g[2023][FOS] - g[2023][CARB]) * 1000))


def rates(x11):
    """x11 = 11 annual values, from the year before the decade to its last year.
    Candidate definitions. Supplement Sect. S.1.4 specifies a linear fit to ln(E) but not the window
    endpoints, so logLSQ10 and logLSQ11 are both consistent with it; the others are for comparison:
      logLSQ10    least-squares slope of ln(E) over the 10 decade years, 100*slope
      cagr10      (E_last/E_first)^(1/9)-1 within the decade
      mean10      mean of the 9 year-on-year changes within the decade
      logLSQ11    least-squares slope of ln(E) over 11 years incl. the preceding year, 100*slope
      cagr11      (E_last/E_preceding)^(1/10)-1 (10 year-on-year steps)"""
    x = x11[1:]
    t = np.arange(len(x))
    return dict(logLSQ10=100 * np.polyfit(t, np.log(x), 1)[0],
                cagr10=100 * ((x[-1] / x[0]) ** (1 / (len(x) - 1)) - 1),
                mean10=100 * np.mean(x[1:] / x[:-1] - 1),
                logLSQ11=100 * np.polyfit(np.arange(11), np.log(x11), 1)[0],
                cagr11=100 * ((x11[-1] / x11[0]) ** 0.1 - 1))


def region(name, y0, y1):
    if name == "World":
        return gfos(y0, y1)
    if name == "World (no carbonation)":
        return series("World", y0, y1)
    if name == "IAS":
        return series("Bunkers", y0, y1)
    if name == "Rest of the world":
        return gfos(y0, y1) - sum(series(n, y0, y1) for n in ("China", "USA", "EU27", "India", "Bunkers"))
    if name == "Rest of the world (no carb.)":
        return series("World", y0, y1) - sum(series(n, y0, y1) for n in ("China", "USA", "EU27", "India", "Bunkers"))
    if name == "Non-OECD excl. China":
        return series("Non-OECD", y0, y1) - series("China", y0, y1)
    return series(name, y0, y1)


# "Non-OECD excl. China" is not in Table 9: Sect. 4 text (p. 1011) gives "3 % yr-1" (no decimal) and 1.7 % yr-1;
# 3.0 below is only a placeholder for that integer value and is not counted in the 18-cell score.
T9 = {"World": (2.4, 0.6), "China": (7.5, 1.9), "USA": (-1.4, -1.2), "EU27": (-1.8, -2.1),
      "India": (6.4, 3.6), "OECD": (-0.9, -1.4), "Non-OECD": (4.9, 1.8), "IAS": (2.6, -1.6),
      "Rest of the world": (1.9, 0.4), "World (no carbonation)": (None, None),
      "Rest of the world (no carb.)": (None, None), "Non-OECD excl. China": (3.0, 1.7)}
print("== Table 9: growth rates (%/yr) under candidate definitions; published in [] ==")
score = {}
for name, pub in T9.items():
    out = []
    for i, (y0, y1) in enumerate(((2004, 2013), (2014, 2023))):
        rr = rates(region(name, y0 - 1, y1))
        out.append(f"{y0}-{y1} [" + ("-" if pub[i] is None else f"{pub[i]:+.1f}") + "] "
                   + " ".join(f"{k}={v:+.3f}" for k, v in rr.items()))
        if pub[i] is not None and name in list(T9)[:9]:
            for k, v in rr.items():
                score.setdefault(k, [0, 0])
                score[k][1] += 1
                score[k][0] += abs(r1(v) - pub[i]) < 1e-9
    print(f"{name:28s} " + " | ".join(out))
print("Table 9 cells (18) reproduced after rounding to 0.1, per definition:",
      {k: f"{a}/{b}" for k, (a, b) in score.items()})
# rounding conventions other than nearest, for logLSQ11; variant B takes World and Rest of the world without carbonation
CONV = dict(nearest=r1, trunc=lambda v: np.trunc(v * 10) / 10, floor=lambda v: np.floor(v * 10) / 10,
            ceil=lambda v: np.ceil(v * 10) / 10)
ALT = {"World": "World (no carbonation)", "Rest of the world": "Rest of the world (no carb.)"}
for lab, alt in (("A as defined", {}), ("B no carbonation", ALT)):
    v = {(n, i): rates(region(alt.get(n, n), y0 - 1, y1))["logLSQ11"]
         for n in list(T9)[:9] for i, (y0, y1) in enumerate(((2004, 2013), (2014, 2023)))}
    print(f"logLSQ11, {lab}: RoW {v[('Rest of the world', 0)]:+.4f} {v[('Rest of the world', 1)]:+.4f}; cells matching "
          + ", ".join(f"{c} {sum(abs(f(x) - T9[n][i]) < 1e-9 for (n, i), x in v.items())}/18" for c, f in CONV.items()))

print("\n== Text, Sect. 3.1.2: global EFOS decadal growth rates (text: 4.3, 3.2, 1.6, 1.0, 2.8, 0.6) ==")
for y0, y1 in ((1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009), (2014, 2023)):
    rr = rates(gfos(y0 - 1, y1))
    print(f"{y0}-{y1}: " + " ".join(f"{k}={v:+.3f}" for k, v in rr.items()))
print("== Text, total emissions EFOS+ELUC (text: 2.0 for 2004-2013, 'zero' for 2014-2023) ==")
for y0, y1 in ((2004, 2013), (2014, 2023)):
    tot = gfos(y0 - 1, y1) + np.array([g[y][LUC] * 1000 for y in range(y0 - 1, y1 + 1)])
    print(f"{y0}-{y1}: " + " ".join(f"{k}={v:+.3f}" for k, v in rates(tot).items()))

print("\n== Text, Sect. 3.1.3 (2023 vs 2022) ==")
e22, e23 = gfos(2022, 2023)
w23 = series("World", 2023, 2023)[0]  # world without the carbonation sink
print(f"EFOS 2023 = {e23/1000:.3f} GtC (text 10.1), change {e23-e22:.0f} MtC (text 0.14 GtC), "
      f"growth {100*(e23/e22-1):.2f}% (text 1.4%); carbonation 2023 = {g[2023][CARB]:.3f} (text 0.21)")
for n, txt_g, txt_s in (("China", 4.9, 31), ("USA", -3.3, 13), ("India", 8.2, 8), ("EU27", -8.4, 7), ("Bunkers", 9.5, 3)):
    a, b = series(n, 2022, 2023)
    print(f"{n:8s} growth {100*(b/a-1):+.2f}% (text {txt_g:+.1f}%), share {100*b/e23:.3f}% of EFOS net of "
          f"carbonation, {100*b/w23:.3f}% of world without carbonation sink (text {txt_s}%)")
four = ("China", "USA", "India", "EU27")
for lab, wf in (("net of carbonation", gfos(2022, 2023)), ("without carbonation sink", series("World", 2022, 2023))):
    row = wf - sum(series(n, 2022, 2023) for n in four)
    print(f"Rest of world incl. bunkers, world {lab}: growth {100*(row[1]/row[0]-1):+.2f}% (text +0.7%), "
          f"share {100*row[1]/wf[1]:.2f}% (text 41%), four regions {100*(1-row[1]/wf[1]):.2f}% (text 59%)")
print(f"GATM 2023 = {g[2023][ATM]:.3f} GtC = {g[2023][ATM]/2.124:.3f} ppm (text 5.9 GtC, 2.79 ppm)")
