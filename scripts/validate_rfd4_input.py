#!/usr/bin/env python3
"""Does this cif actually contain what the contig asks for? Run it on the CLUSTER.

    python3 validate_rfd4_input.py inputs/C12_dimer_context_rfd4.cif \
        --contig "A4-138, 20-65, A140-274, /0, L4-138, /0, C4-138"

Needs only gemmi. Exits 1 on any failure, so it can gate an sbatch.

WHY. RFD4 reads mmCIF through atomworks and resolves BOTH the contig and the
condition selections against the LABEL columns, not the auth ones. gemmi writes
auth-correct files whose label columns are wrong, so a file that looks perfect
in PyMOL matches nothing. A broken label_seq_id is THE failure mode of a
hand-built fused input in this project, and it has produced two DIFFERENT
symptoms from one cause:

    ValueError: Preserved segment 'L4-138' matched no atoms in the input
    ValueError: res_id values are not in non-decreasing order for chain 'A'

and, earlier and more quietly, a contig that silently emitted the WRONG NUMBER
OF CHAINS with exit 0 -- a chain whose res_id goes backwards gets split at the
discontinuity. So "the job ran and the chains are wrong" is a known outcome of
bad labels, not evidence the contig is wrong.

The four invariants, all of which the shipped example satisfies:
    label_seq_id   == auth_seq_id
    label_asym_id  == auth_asym_id
    label_entity_id is numeric  (atomworks casts it to int16)
    label_seq_id non-decreasing within each label_asym_id
"""
import argparse
import re
import sys

import gemmi


def parse_contig(contig):
    """Yield (chain, lo, hi) for each preserved segment."""
    segs = []
    for tok in contig.split(","):
        tok = tok.strip()
        if not tok or tok == "/0":
            continue
        m = re.fullmatch(r"([A-Za-z0-9]+?)(\d+)-(\d+)", tok)
        if m and not re.fullmatch(r"\d+-\d+", tok):
            segs.append((m.group(1), int(m.group(2)), int(m.group(3))))
    return segs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cif")
    ap.add_argument("--contig", default=None)
    args = ap.parse_args()

    doc = gemmi.cif.read(args.cif)
    blk = doc.sole_block()
    g = lambda t: list(blk.find_values("_atom_site." + t))
    l_asym, a_asym = g("label_asym_id"), g("auth_asym_id")
    l_seq, a_seq = g("label_seq_id"), g("auth_seq_id")
    ent = g("label_entity_id")

    ok = True

    def check(label, cond, detail=""):
        nonlocal ok
        print(f"  {'OK  ' if cond else 'FAIL'}  {label}{'' if cond else '   ' + detail}")
        ok &= bool(cond)

    print(f"=== {args.cif}  ({len(l_asym)} atoms)")

    bad = next((i for i, (x, y) in enumerate(zip(l_seq, a_seq)) if x != y), None)
    check("label_seq_id == auth_seq_id", bad is None,
          f"first diff at atom {bad}: {l_seq[bad] if bad is not None else ''} vs "
          f"{a_seq[bad] if bad is not None else ''}")

    bad = next((i for i, (x, y) in enumerate(zip(l_asym, a_asym)) if x != y), None)
    check("label_asym_id == auth_asym_id", bad is None,
          f"first diff at atom {bad}: {l_asym[bad] if bad is not None else ''} vs "
          f"{a_asym[bad] if bad is not None else ''}")

    nonnum = sorted({e for e in ent if not e.strip().isdigit()})
    check("label_entity_id numeric", not nonnum, f"non-numeric: {nonnum[:5]}")

    last, bad = {}, None
    for i, (a, s) in enumerate(zip(l_asym, l_seq)):
        v = int(s)
        if a in last and v < last[a]:
            bad = (a, last[a], v)
            break
        last[a] = v
    check("label_seq_id non-decreasing", bad is None,
          f"chain {bad[0]}: {bad[1]} -> {bad[2]}" if bad else "")

    # what chains/residues actually exist, by LABEL
    present = {}
    for a, s in zip(l_asym, l_seq):
        present.setdefault(a, set()).add(int(s))
    print("\n  chains present (by label_asym_id):")
    for c in sorted(present):
        r = sorted(present[c])
        print(f"    {c!r:5}  {len(r):4d} residues  span {r[0]}-{r[-1]}")

    if args.contig:
        print(f"\n  contig: {args.contig}")
        total = 0
        for c, lo, hi in parse_contig(args.contig):
            have = present.get(c, set())
            miss = [n for n in range(lo, hi + 1) if n not in have]
            total += (hi - lo + 1)
            if miss:
                ok = False
                print(f"    FAIL  {c}{lo}-{hi}: {len(miss)} of {hi-lo+1} missing"
                      f" (e.g. {miss[:6]})"
                      + ("   <-- CHAIN ABSENT" if c not in present else ""))
            else:
                print(f"    OK    {c}{lo}-{hi}: {hi-lo+1} residues")
        print(f"\n  preserved residues in contig: {total}")
        print(f"  => expect output total = {total} + linker, "
              f"across {args.contig.count('/0') + 1} chains")

    print()
    if not ok:
        sys.exit("VALIDATION FAILED -- do not submit this input")
    print("all checks passed")


if __name__ == "__main__":
    main()
