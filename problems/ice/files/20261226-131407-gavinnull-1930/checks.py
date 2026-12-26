"""water.py check output for the 50 source frames, each in the model it was relaxed in (label prefix).
usage: checks.py frames.xyz [relaxed.json ...]  (relaxed frames: parameters registered in water.MODELS as 'probe-q...')
"""
import sys, json
import water

path = sys.argv[1]
lines = open(path, encoding="utf-8").read().splitlines()
labels = [lines[i + 1].split("label=")[1] for i in range(len(lines)) if lines[i].strip().isdigit()]
for lab, (_, mols) in zip(labels, water.read(path)):
    name = lab[2:]
    model = "tip4p-ice" if name.startswith("tip4p-ice") else "tip4p-2005" if name.startswith("tip4p-2005") else "tip4p"
    print(f"{lab}: {water.line(water.report(mols, model))}")
for js in sys.argv[2:]:
    data = json.load(open(js))
    q, d, s, e = data["q"], data["d"], data["sigma"], data["eps"]
    name = f"probe-q{q}"
    water.MODELS[name] = (q, d, 4 * e * s ** 12, 4 * e * s ** 6)
    for r in data["rows"]:
        print(f"relaxed {r['label']}: {water.line(water.report(r['xyz'], name))}")
