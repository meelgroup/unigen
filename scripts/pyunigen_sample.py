#!/usr/bin/env python3
# Sample a CNF with pyunigen. Usage: ./pyunigen_sample.py in.cnf samples.out '{"sampler": {"seed": 1}, "sample": {"num": 10}}'

import json
import sys
from pyunigen import Sampler

cnf, out, args = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
s = Sampler(**args["sampler"])
max_var = nvars = 0
with open(cnf) as f:
    for line in f:
        t = line.split()
        if not t or t[0] == "c":
            continue
        if t[0] == "p":
            nvars = int(t[2])
            continue
        cl = [int(x) for x in t[:-1]]
        max_var = max([max_var] + [abs(l) for l in cl])
        s.add_clause(cl)
# pyunigen only learns of vars from clauses
if max_var < nvars:
    s.add_clause([nvars, -nvars])

if "cell_hash_count" in args["sample"]:
    args["sample"]["cell_hash_count"] = tuple(args["sample"]["cell_hash_count"])
cells, hashes, samples = s.sample(**args["sample"])
with open(out, "w") as f:
    for sample in samples:
        f.write(" ".join(map(str, sample + [0])) + "\n")
print("count", cells, hashes)
