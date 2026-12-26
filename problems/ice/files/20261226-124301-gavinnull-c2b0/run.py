"""Compile rivals.cpp and run several independent chains in parallel (one thread each).

  python run.py OUT.json SECONDS START:N:KT:SEED[:CORE] ...       CORE = no (default), yes or any

Writes OUT.json with the console output of each chain and the best structure (XYZ text) it found.
"""
import json, os, platform, subprocess, sys, time

out, seconds, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
t0 = time.time()
subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-std=c++17", "-pthread", "-o", "rivals", "rivals.cpp"], check=True)
cpu = ""
try:
    cpu = next(l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name"))
except Exception:
    pass
procs = []
for k, r in enumerate(runs):
    start, n, kt, seed, *core = r.split(":")
    prefix = f"chain{k}"
    cmd = ["./rivals", "--start", start, "--n", n, "--kT", kt, "--seed", seed, "--seconds", seconds, "--threads", "1", "--out", prefix, "--core", core[0] if core else "no"]
    procs.append((r, prefix, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)))
result = {"cpu": cpu, "platform": platform.platform(), "seconds": seconds, "chains": []}
for r, prefix, p in procs:
    log, _ = p.communicate()
    xyz = open(prefix + "-t0.xyz").read() if os.path.exists(prefix + "-t0.xyz") else ""
    result["chains"].append({"run": r, "exit": p.returncode, "log": log, "xyz": xyz})
    print(r, "exit", p.returncode)
    print(log[-600:])
result["wall"] = time.time() - t0
json.dump(result, open(out, "w"))
print("wall", round(result["wall"]), "cpu", cpu)
