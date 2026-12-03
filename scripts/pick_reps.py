"""Pick one representative design per linker cluster across several project dirs."""
import argparse, os
import numpy as np, pandas as pd, gemmi

ap = argparse.ArgumentParser()
ap.add_argument("dirs", nargs="+")
ap.add_argument("-t", "--table", default="table0")
ap.add_argument("--min-clash", type=float, default=4.5)
ap.add_argument("--rmsd", type=float, default=1.0)
ap.add_argument("-o", "--out", required=True)
a = ap.parse_args()

CLASH = "linker_clash_min_linker_clash_dist"
rows = []
for d in a.dirs:
    d = os.path.abspath(d)
    df = pd.read_csv(f"{d}/{a.table}.tsv", sep="\t")
    df = df[(df["rfdiffusion4_status"] == "OK") & (df[CLASH] > a.min_clash)]
    for _, r in df.iterrows():
        cif = os.path.join(d, str(r["rfdiffusion4_path"]))
        st = gemmi.read_structure(cif)
        ca = np.array([x["CA"][0].pos.tolist() for x in st[0]["A"] if x.find_atom("CA", "*")])
        n, L = int(r["subunit_len"]), int(r["rfdiffusion4_linker_len"])
        rows.append((os.path.basename(d) + "__" + str(r["name"]), L, float(r[CLASH]), ca[n:n + L]))

reps = []
for L in sorted({r[1] for r in rows}):
    kept = []
    for name, _, clash, xyz in sorted((r for r in rows if r[1] == L), key=lambda r: -r[2]):
        if not any(np.sqrt(((xyz - k[3]) ** 2).sum(1).mean()) < a.rmsd for k in kept):
            kept.append((name, clash, xyz, xyz))
    print(f"length {L}: {sum(1 for r in rows if r[1]==L)} passing designs -> {len(kept)} representatives")
    reps += [(k[0], L, k[1]) for k in kept]
open(a.out, "w").write("\n".join(r[0] for r in reps) + "\n")
print("total representatives:", len(reps), "->", a.out)
