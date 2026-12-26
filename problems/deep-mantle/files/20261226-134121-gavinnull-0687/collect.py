import json, sys, glob
out = {}
logs = sorted(glob.glob('remote_logs/*.txt')) + glob.glob('remote_logs/run_modes.log')
for f in logs:  # stdout lines of run_modes.py: "<mode> {json}"
    for line in open(f):
        if line[:1].isdigit() and ' {' in line:
            name, js = line.split(' ', 1)
            out[name] = json.loads(js)
if out:
    json.dump(out, open('modes.json', 'w'), indent=1)
else:
    out = json.load(open('modes.json'))
REC = {'1S11': (2347.534, 0.086, 0.144, 0.803), '1S12': (2555.046, 0.109, 0.222, 1.125), '1S13': (2766.226, 0.125, 0.299, 1.428),
       '1S14': (2975.766, 0.127, 0.343, 1.533), '2S15': (3240.840, 0.084, 0.353, 1.717), '2S16': (3443.445, 0.161, 0.667, 2.900),
       '2S17': (3657.406, 0.209, 0.906, 3.659), '2S25': (5398.204, 0.728, 3.213, 8.244), '3S26': (5620.473, 0.933, 4.036, 9.899)}
K13 = {'1S11': 2347.58, '1S12': 2555.09, '1S13': 2766.28, '1S14': 2975.83, '2S15': 3240.91, '2S16': 3443.51, '2S25': 5398.30, '3S26': 5620.57}
print('mode  f_mine  f_record  f_K13  KE<300km  B100 B191 B391 (mine | record)  max rel |mine-reduced|  s0 quad/FD-1')
for m in REC:
    if m not in out:
        print(m, 'missing'); continue
    r = out[m]; b = r['B2_mine']
    B100, B191, B391 = b[0], sum(b[:2]), sum(b[:4])
    red = max(abs(x - y) / max(abs(y), 1e-12) for s in (2, 4, 6) for x, y in zip(r[f'B{s}_mine'], r[f'B{s}_reduced']))
    fd = r['s0_quad_uHz_per_unit'] / r['s0_fd_uHz_per_unit'] - 1
    print(f"{m} {r['f']:.3f} {REC[m][0]:.3f} {K13.get(m, float('nan')):.2f} {r['ke300']:.3f}  "
          f"{B100:.3f} {B191:.3f} {B391:.3f} | {REC[m][1]:.3f} {REC[m][2]:.3f} {REC[m][3]:.3f}  {red:.1e}  {fd:+.5f}")
