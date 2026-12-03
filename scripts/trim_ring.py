"""Trim extra residues from every chain of a ring file, keeping the original numbering."""
import argparse, gemmi

ap = argparse.ArgumentParser()
ap.add_argument("ring")
ap.add_argument("--n", type=int, default=0, help="extra residues to remove at each N-terminus")
ap.add_argument("--c", type=int, default=0, help="extra residues to remove at each C-terminus")
ap.add_argument("-o", "--out", required=True, help="output .pdb")
a = ap.parse_args()

st = gemmi.read_structure(a.ring)
new = gemmi.Structure()
model = gemmi.Model("1")
for ch in st[0]:
    first, last = ch[0].seqid.num, ch[len(ch) - 1].seqid.num
    nc = gemmi.Chain(ch.name)
    for res in ch:
        if first + a.n <= res.seqid.num <= last - a.c:
            nc.add_residue(res)
    model.add_chain(nc)
    print(ch.name, f"{first}-{last}", "->", f"{first + a.n}-{last - a.c}", len(nc), "residues")
new.add_model(model)
new.write_pdb(a.out)
