#!/usr/bin/env python3
"""ring_trim core: trim a ring, find ring neighbours by geometry, write RFD4 inputs.

Given a ring of identical subunits (one chain each, e.g. an AlphaFold3 C12 model),
this

  1. keeps residues  first + n_term .. last - c_term  of every chain (the original
     numbering is kept, as scripts/trim_ring.py does),
  2. finds, for every chain, the chain that follows it around the ring: the one
     whose trimmed N-terminus lies closest to this chain's trimmed C-terminus,
  3. checks that following "next" visits every chain once (the ring closes),
  4. writes the same three CIFs scripts/setup_project.py::build_c12_templates
     writes (fused dimer, context, fused trimer), with neighbours chosen by that
     geometry instead of by chain-letter order,
  5. writes <name>.json with every number a later step needs.

Importable (``build``) and runnable (``python ring_trim_core.py --help``).
"""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from pathlib import Path

import gemmi
import numpy as np

MIN_KEPT = 10  # fewer residues than this left after trimming is surely a mistake


# ---------------------------------------------------------------- geometry
def _ca(res) -> np.ndarray:
    p = res.find_atom("CA", "*").pos
    return np.array([p.x, p.y, p.z])


def polymer_chains(model) -> list[tuple[str, list]]:
    """(chain name, residues that have a CA) for every chain that has any."""
    out = []
    for ch in model:
        res = [r for r in ch if r.find_atom("CA", "*")]
        if res:
            out.append((ch.name, res))
    return out


def ring_neighbours(cterm: np.ndarray, nterm: np.ndarray) -> dict:
    """Who follows whom, from C-terminus -> N-terminus distances.

    ``cterm[i]`` / ``nterm[i]`` are the trimmed termini of chain i. Returns
    ``next`` (index per chain), the gap each chain has to its successor, the
    margin (second-best / best distance, so a value near 1 means the choice was
    a coin toss) and whether following ``next`` from chain 0 visits all chains
    once and returns to 0.
    """
    n = len(cterm)
    d = np.linalg.norm(cterm[:, None, :] - nterm[None, :, :], axis=2)
    np.fill_diagonal(d, np.inf)
    nxt = d.argmin(axis=1)
    gaps = d[np.arange(n), nxt]
    srt = np.sort(d, axis=1)
    margin = srt[:, 1] / np.maximum(srt[:, 0], 1e-9)

    seen, cur = [0], int(nxt[0])
    while cur != 0 and cur not in seen:
        seen.append(cur)
        cur = int(nxt[cur])
    closed = cur == 0 and len(seen) == n
    return {"next": nxt, "gaps": gaps, "margin": margin, "closed": closed}


# ---------------------------------------------------------------- CIF writing
def _trim_chain(model, src_chain: str, new_name: str, start: int, end: int, offset: int = 0):
    new_chain = gemmi.Chain(new_name)
    for res in model[src_chain]:
        if start <= res.seqid.num <= end:
            r = res.clone()
            r.seqid = gemmi.SeqId(res.seqid.num + offset, " ")
            r.label_seq = res.seqid.num + offset
            r.subchain = new_name
            new_chain.add_residue(r)
    return new_chain


def _fix_entity_ids(st) -> None:
    ent_map = {}
    for i, ent in enumerate(st.entities, start=1):
        ent.name = str(i)
        for sub in ent.subchains:
            ent_map[sub] = str(i)
    for model in st:
        for chain in model:
            for res in chain:
                res.entity_id = ent_map.get(res.subchain, "1")


def _write_cif(chains_list, path: Path) -> None:
    """Write chains as mmCIF, with the _entity_poly_seq loop Boltz's parser needs."""
    new_st = gemmi.Structure()
    new_model = gemmi.Model("1")
    for ch in chains_list:
        new_model.add_chain(ch)
    new_st.add_model(new_model)
    new_st.setup_entities()
    _fix_entity_ids(new_st)
    doc = new_st.make_mmcif_document()
    block = doc.sole_block()
    entity_seqs: dict[str, list[str]] = {}
    for chain in new_model:
        subchain = list(chain)[0].subchain if list(chain) else chain.name
        entity_id = None
        for i, ent in enumerate(new_st.entities, start=1):
            if subchain in ent.subchains:
                entity_id = str(i)
                break
        if entity_id and entity_id not in entity_seqs:
            entity_seqs[entity_id] = [r.name for r in chain if r.find_atom("CA", "*")]
    loop = block.init_loop("_entity_poly_seq.", ["entity_id", "num", "mon_id", "hetero"])
    for eid, seq in entity_seqs.items():
        for i, res_name in enumerate(seq, start=1):
            loop.add_row([eid, str(i), res_name, "n"])
    doc.write_file(str(path))


# ---------------------------------------------------------------- main routine
def build(
    src: str | Path,
    out_dir: str | Path,
    name: str,
    n_term: int = 0,
    c_term: int = 0,
    tm_start: int | None = None,
    tm_end: int | None = None,
    anchor: str | None = None,
) -> dict:
    """Do everything for one ring. Returns the dict that is also written as JSON."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    info: dict = {"name": name, "status": "OK", "n_trim": n_term, "c_trim": c_term}

    st = gemmi.read_structure(str(src))
    model = st[0]
    chains = polymer_chains(model)
    names = [c for c, _ in chains]
    if len(chains) < 4:
        raise ValueError(f"need at least 4 chains for a context (A, B and two flanks), found {len(chains)}")

    # Every chain must cover the same numbering range.
    spans = {(res[0].seqid.num, res[-1].seqid.num, len(res)) for _, res in chains}
    if len(spans) != 1:
        raise ValueError(f"chains differ in numbering/length: {sorted(spans)}")
    first, last, length = next(iter(spans))
    if length != last - first + 1:
        raise ValueError(f"residue numbering has gaps ({length} residues over {first}-{last})")

    start, end = first + n_term, last - c_term
    sub_len = end - start + 1
    if n_term < 0 or c_term < 0:
        raise ValueError("n_term and c_term must be >= 0")
    if sub_len < MIN_KEPT:
        raise ValueError(f"only {sub_len} residues left after trimming {n_term}+{c_term} of {length}")
    info.update(
        n_chains=len(chains), first=first, last=last, full_len=length,
        start=start, end=end, subunit_len=sub_len,
    )

    # Neighbours by geometry, on the trimmed termini.
    cterm = np.array([_ca(next(r for r in res if r.seqid.num == end)) for _, res in chains])
    nterm = np.array([_ca(next(r for r in res if r.seqid.num == start)) for _, res in chains])
    nb = ring_neighbours(cterm, nterm)
    gaps = nb["gaps"]
    info.update(
        ring_ok=bool(nb["closed"]),
        gap_min=round(float(gaps.min()), 2),
        gap_max=round(float(gaps.max()), 2),
        gap_mean=round(float(gaps.mean()), 2),
        margin_min=round(float(nb["margin"].min()), 2),
    )

    a_idx = names.index(anchor) if anchor else 0
    if anchor and anchor not in names:
        raise ValueError(f"anchor chain {anchor!r} not in {names}")
    if not nb["closed"]:
        info["status"] = "error: ring not closed (following 'next' does not visit every chain once)"
        info["next"] = {names[i]: names[int(j)] for i, j in enumerate(nb["next"])}
        _dump(info, out_dir, name)
        return info

    nxt = [int(j) for j in nb["next"]]
    prv = [0] * len(nxt)
    for i, j in enumerate(nxt):
        prv[j] = i
    order, cur = [], a_idx
    for _ in range(len(nxt)):
        order.append(names[cur])
        cur = nxt[cur]
    b_idx = nxt[a_idx]
    l_idx = prv[a_idx]
    c_idx = nxt[b_idx]
    a, b, chain_l, chain_c = names[a_idx], names[b_idx], names[l_idx], names[c_idx]

    # Merged chain A = subunit A, a one-number gap, subunit B (offset = subunit_len + 1).
    offset = sub_len + 1
    b_start, b_end = start + offset, end + offset
    info.update(
        chain_a=a, chain_b=b, chain_l=chain_l, chain_c=chain_c,
        ring_order=">".join(order),
        a_start=start, a_end=end, b_start=b_start, b_end=b_end,
        l_start=start, l_end=end, c_start=start, c_end=end,
        linker_n_anchor=end, linker_c_anchor=b_start,
        tm_start=tm_start, tm_end=tm_end,
    )

    def fused():
        ch = gemmi.Chain("A")
        for res in _trim_chain(model, a, "A", start, end, 0):
            ch.add_residue(res.clone())
        for res in _trim_chain(model, b, "A", start, end, offset):
            ch.add_residue(res.clone())
        return ch

    dimer_path = out_dir / f"{name}_dimer_fused.cif"
    context_path = out_dir / f"{name}_context.cif"
    trimer_path = out_dir / f"{name}_trimer_fused.cif"

    _write_cif([fused()], dimer_path)
    _write_cif(
        [fused(), _trim_chain(model, chain_l, chain_l, start, end), _trim_chain(model, chain_c, chain_c, start, end)],
        context_path,
    )
    trimer = gemmi.Chain("A")
    num = 1
    for src_chain in (a, b, chain_c):
        for res in model[src_chain]:
            if start <= res.seqid.num <= end:
                r = res.clone()
                r.seqid = gemmi.SeqId(num, " ")
                r.label_seq = num
                r.subchain = "A"
                trimer.add_residue(r)
                num += 1
    _write_cif([trimer], trimer_path)

    # The fixed sequence RFD4 will see (subunit A), for the record.
    info["subunit_sequence"] = gemmi.one_letter_code([r.name for r in dict(chains)[a] if start <= r.seqid.num <= end])
    info.update(
        context_cif=str(context_path.resolve()),
        dimer_fused_cif=str(dimer_path.resolve()),
        trimer_fused_cif=str(trimer_path.resolve()),
    )
    _dump(info, out_dir, name)
    return info


def _dump(info: dict, out_dir: Path, name: str) -> None:
    (Path(out_dir) / f"{name}.json").write_text(json.dumps(info, indent=2))


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--src", required=True, help="ring structure (.cif/.pdb)")
    p.add_argument("--name", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--n-term", type=int, default=0)
    p.add_argument("--c-term", type=int, default=0)
    p.add_argument("--tm-start", type=int, default=None)
    p.add_argument("--tm-end", type=int, default=None)
    p.add_argument("--anchor", default=None, help="chain to use as subunit A (default: first chain)")
    a = p.parse_args()
    try:
        info = build(a.src, a.out_dir, a.name, a.n_term, a.c_term, a.tm_start, a.tm_end, a.anchor)
        print(f"{a.name}: {info['status']} subunit_len={info.get('subunit_len')} gap {info.get('gap_min')}-{info.get('gap_max')} A/B/L/C = "
              f"{info.get('chain_a')}/{info.get('chain_b')}/{info.get('chain_l')}/{info.get('chain_c')}")
    except Exception as exc:  # recorded, not raised: the collector turns it into a status
        Path(a.out_dir).mkdir(parents=True, exist_ok=True)
        _dump({"name": a.name, "status": f"error: {exc.__class__.__name__}: {exc}"}, Path(a.out_dir), a.name)
        traceback.print_exc(file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
