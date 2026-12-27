"""Check the published MATLAB models and optionally export their exact JSON bytes.

Run from the directory containing Random/, S1_runs.csv and S9_binary.csv:
    python export_instances.py
    python export_instances.py --output ECCM_instances.zip

Use --root PATH if running from another directory. Requires NumPy and SciPy.
"""

import argparse
import csv
import hashlib
import io
import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.io import loadmat


def check(ok, message):
    if not ok:
        raise ValueError(message)


def csv_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode_model(data, n, m, p):
    # MATLAB jsonencode writes fields in insertion order, with flat vectors.
    shapes = {"A": (m, n), "b": (m,), "C": (p, n), "d": (n,), "u": (n,),
              "E": (0,), "h": (0,)}
    check(set(data) == set(shapes), "Unexpected MATLAB structure")
    model = {}
    for key, shape in shapes.items():
        vector = np.asarray(data[key])
        check(vector.shape == shape and np.isfinite(vector).all()
              and np.array_equal(vector, vector.astype(np.int64)),
              "Unexpected shape or noninteger entry in " + key)
        model[key] = vector.astype(np.int64).tolist()
    return json.dumps(model, separators=(",", ":")).encode("utf-8")


def read_family(root, family, directory, results, count):
    folder = root / "Random" / directory
    packing = family == "packing"
    if packing:
        info = json.loads((folder / "fixe.json").read_bytes())
        for name, key in [("instances.mat", "empreinte_mat"), ("plan.csv", "empreinte_csv")]:
            check(digest((folder / name).read_bytes()) == info[key],
                  f"Unexpected bytes in {folder / name}. Check line endings.")
    models = loadmat(folder / "instances.mat", simplify_cells=True,
                     variable_names=["D"])["D"]["P"]
    plan = csv_rows(folder / "plan.csv")
    stride = 4 if packing else 1
    runs = defaultdict(list)
    for row in csv_rows(root / results):
        runs[row["instance"]].append(row)
    check(len(models) == len(runs) == count and len(plan) == stride * count,
          f"Incorrect {family} instance count")
    configs = Counter()
    records = []
    for i, model in enumerate(models):
        block = plan[i * stride:(i + 1) * stride]
        row = block[0]
        n, m, p = (int(row[k]) for k in ("n", "m", "p"))
        rep = int(row["replicate" if packing else "replication"])
        instance = (f"n{n:03d}_m{m:03d}" if packing else f"B_n{n:02d}_m{m:02d}")
        instance += f"_p{p}_r{rep:02d}"
        data = encode_model(model, n, m, p)
        sha = digest(data)
        check(all(a["id" if packing else "instance"] == instance and
                  a["problem_sha256" if packing else "sha256"] == sha for a in block),
              f"Plan mismatch for {instance}")
        matches = runs.pop(instance, [])
        check(len(matches) == 4 and {a["method"] for a in matches} ==
              {"ECCM", "Jorge", "Boland", "O2ES"} and
              all(a["sha256"] == sha and tuple(int(a[k]) for k in
                  ("n", "m", "p", "replication")) == (n, m, p, rep) for a in matches),
              f"Result mismatch for {instance} in {results}")
        configs[n, m, p] += 1
        path = f"{family}/{instance}.json"
        records.append(((family, instance, n, m, p, rep, path, sha), data))
    check(not runs and set(configs.values()) == {30}, f"Unmatched {family} records")
    print(f"{family}: {count} models in {len(configs)} configurations, "
          f"{4 * count} matching result rows")
    return records


def export(path, records):
    index = io.StringIO()
    writer = csv.writer(index, lineterminator="\n")
    writer.writerow(["family", "instance", "n", "m", "p", "replication", "file", "sha256"])
    # A fixed entry date and order keep the export stable between runs.
    def add(archive, name, payload):
        archive.writestr(zipfile.ZipInfo(name), payload, compress_type=zipfile.ZIP_DEFLATED)

    with zipfile.ZipFile(path, mode="x") as archive:
        for row, data in sorted(records):
            writer.writerow(row)
            add(archive, row[-2], data)
        add(archive, "index.csv", index.getvalue())
        add(archive, "README.txt", """ECCM random benchmarks (Section 5)

Use index.csv to match each model to its four rows in S1_runs.csv (packing)
or S9_binary.csv (binary). Each JSON file contains the exact UTF-8 bytes
used for the corresponding SHA-256 fingerprint. Do not reformat the file
before checking its digest.

The decision vector x has n integer entries, with 0 <= x <= u and A x <= b.
All p rows of C are maximized. Among Pareto-efficient decisions, maximize
the preference d' x. The empty arrays E and h indicate no equalities.
The binary models have u = (1,...,1). Each matrix is stored by rows.
""")
    with zipfile.ZipFile(path) as archive:
        check(archive.testzip() is None, "ZIP integrity check failed")
        for row, _ in records:
            check(digest(archive.read(row[-2])) == row[-1], f"Export mismatch for {row[1]}")
    print(f"Verified {len(records)} JSON files in {path}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path.cwd(),
                     help="directory containing Random/, S1_runs.csv and S9_binary.csv")
    cli.add_argument("--output", type=Path, help="create a new ZIP file at this path")
    args = cli.parse_args()
    records = read_family(args.root, "packing", "plan30", "S1_runs.csv", 1080)
    records += read_family(args.root, "binary", "robustesse", "S9_binary.csv", 180)
    check(len({row[-1] for row, _ in records}) == 1260, "Duplicate instance fingerprint")
    print("All 1,260 model fingerprints agree with the plans and 5,040 reported runs.")
    if args.output:
        export(args.output, records)


if __name__ == "__main__":
    main()
