"""Rebuild the public S7 and S8 tables from the archived measurements.
Run in the supplement with Python 3.10+ and assertions enabled. No solver is run.
"""
from pathlib import Path
from collections import Counter, defaultdict
from statistics import mean
import csv
import math

if not __debug__:
    raise RuntimeError("Please enable assertions before running this audit.")
root = Path(__file__).resolve().parent
raw = root / "Random" / "mesures30"
methods = ("ECCM", "Jorge", "Boland", "O2ES")
control = "ablation"

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

def vector(r):
    v = tuple(map(int, r["decision"].strip("[]").split()))
    assert len(v) == int(r["n"])
    return v

def main():
    observations = read(root / "S1_runs.csv")
    controls = read(root / "S6_control.csv")
    reference = read(raw / "audit.csv")
    assert (len(observations), len(controls), len(reference)) == (4320, 1080, 1080)
    assert set(r["method"] for r in observations) == set(methods)
    assert all(r["method"] == control for r in controls)
    blocks = defaultdict(dict)
    by_group = defaultdict(list)
    for r in observations + controls:
        h, m = r["sha256"], r["method"]
        assert m not in blocks[h]
        blocks[h][m] = r
        by_group[r["n"], r["m"], r["p"], m].append(r)
    assert len(blocks) == len({r["sha256"] for r in reference}) == 1080
    output = []
    for ref in reference:
        h = ref["sha256"]
        rows = blocks[h]
        assert set(rows) == set(methods) | {control}
        for x in rows.values():
            assert all(x[k] == ref[k] for k in ("instance", "n", "m", "p", "replication"))
            assert x["status"] == "OPTIMAL" and float(x["elapsed_s"]) <= 300
            assert x["proof"] == x["verified_feasible"] == x["verified_efficient"] == "1"
            assert int(x["value"]) == int(x["verified_optimum"]) == int(ref["optimum"])
            assert int(x["upper_bound"]) == int(ref["optimum"])
            assert int(x["calls"]) == int(x["completed"])
        assert int(ref["timely_proofs"]) == sum(int(x["proof"]) for x in rows.values())
        assert int(ref["efficient_decisions"]) == sum(int(x["verified_efficient"]) for x in rows.values())
        primary = [rows[m] for m in methods]
        decisions = {vector(x) for x in primary}
        values = {int(x["value"]) for x in primary}
        check = rows[control]
        row = {k:ref[k] for k in ("instance", "sha256", "n", "m", "p", "replication", "feasible", "optimum", "unconstrained")}
        row.update({"value_"+m: rows[m]["value"] for m in methods})
        row.update(main_runs=len(primary),
                   main_timely_proofs=sum(int(x["proof"]) for x in primary),
                   main_efficient_returns=sum(int(x["verified_efficient"]) for x in primary),
                   distinct_main_decisions=len(decisions),
                   distinct_main_values=len(values),
                   different_decisions_same_value=int(len(decisions)>1 and len(values)==1),
                   control_value=check["value"],
                   control_timely_proof=check["proof"],
                   control_efficient_return=check["verified_efficient"])
        output.append(row)
    output.sort(key=lambda r: tuple(int(r[k]) for k in ("p", "n", "m", "replication")))
    summary = read(raw / "configurations.csv")
    assert len(summary) == len(by_group) == 180
    seen = set()
    for s in summary:
        key = (s["n"], s["m"], s["p"], s["methode"])
        assert key not in seen
        seen.add(key)
        q = by_group[key]
        assert sorted(int(r["replication"]) for r in q) == list(range(1,31))
        assert int(s["instances"]) == int(s["preuves"]) == 30
        for label, field in (("temps_moyen","elapsed_s"), ("nb_moyen","completed"), ("preference_moyenne","value")):
            assert math.isclose(float(s[label]),mean(float(r[field]) for r in q),abs_tol=1e-12)
    assert seen == set(by_group)
    write(root / "S7_audit.csv", output)
    write(root / "S8_summary.csv", [s for s in summary if s["methode"] in methods])
    write(root / "S8_control.csv", [s for s in summary if s["methode"] == control])
    print("Instances grouped by number of distinct primary decisions", sorted(Counter(r["distinct_main_decisions"] for r in output).items()))
    print("Instances with different decisions at one optimum",sum(r["different_decisions_same_value"] for r in output))
    print("Main proofs",sum(r["main_timely_proofs"] for r in output),"Control proofs",sum(int(r["control_timely_proof"]) for r in output))
    print("Instances with different decisions by p", sorted(Counter(r["p"] for r in output if r["different_decisions_same_value"]).items()))
    for group in (observations,controls):
        for m in dict.fromkeys(r["method"]for r in group):
            b = [s for s in group if s["method"]==m]
            print(m, sum(int(s["completed"]) for s in b), "solves, mean time (ms)",round(1000*mean(float(s["elapsed_s"])for s in b),4))

if __name__ == "__main__":
    main()
