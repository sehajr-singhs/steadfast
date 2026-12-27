"""check_fastsim.py was stopped during the last base fault (bus inv4) to free the CPU; this turns its printed output
(check_fastsim.log, verbatim) into check_fastsim.json. Nothing is added: the base bus inv4 fault is reported as not checked."""
import json, re, pathlib
HERE = pathlib.Path(__file__).parent
out = {"note": "base 'bus inv4' not checked (run stopped)"}
for line in open(HERE / "check_fastsim.log"):
    m = re.match(r"(weak|base) (sag [\d.]+|bus inv\d) fails (\d+) stored (\d+) mismatch (\d+)", line)
    if m:
        out.setdefault(m[1], {}).setdefault("per_fault", {})[m[2]] = dict(fails=int(m[3]), stored_fails=int(m[4]), mismatches=int(m[5]))
    elif line.startswith("weak {"):
        out["weak"]["exact"] = json.loads(line[5:])
json.dump(out, open(HERE / "check_fastsim.json", "w"), indent=1)
print(json.dumps(out, indent=1))
