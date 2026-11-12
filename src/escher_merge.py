#!/usr/bin/env python3
"""
escher_merge.py - merge several Escher map JSON files into one (stdlib only).

One map is the HUB; every other map is placed on one side of it. Node, reaction
and segment IDs are renumbered so they cannot clash, and primary metabolite nodes
that share a bigg_id with the hub are collapsed onto the hub's node (the maps
become one connected graph). Maps with no shared metabolite can be joined with a
bridging reaction.

Example:
  python escher_merge.py --hub Glycolysis.json \
      --add Pentose.json:right --add Fructose.json:left \
      --add Galactose.json:above \
      --bridge "PGMT:g1p[c]=g6p[c]" \
      -o merged.json

  --add FILE:SIDE   SIDE = left | right | above | below   (repeatable)
  --bridge SPEC     ID:metA=metB (reversible) or ID:metA>metB (irreversible).
                    Both metabolites must already exist as primary nodes. Added
                    as a 2-segment reaction between existing nodes (repeatable).
  --no-collapse     keep every map's own copy of shared metabolites
  --gap N           space between maps (default 200)
  --stagger N       offset used when a map shares nothing with the hub, so the
                    bridge line is not drawn straight through hub nodes (600)
  --name TEXT       map_name for the output
"""
import argparse, copy, json, os, sys

# Windows consoles (cp1252) cannot print some characters found in file names, e.g. a
# non-breaking hyphen. Print them as \uXXXX escapes instead of crashing.
for _s in (sys.stdout, sys.stderr):
    try: _s.reconfigure(errors="backslashreplace")
    except Exception: pass

prim = lambda n: n["node_type"] == "metabolite" and n.get("node_is_primary")
mx = lambda d: max((int(k) for k in d), default=-1)


def load(path):
    with open(path, encoding="utf-8-sig") as f:
        data = json.load(f)
    if not (isinstance(data, list) and len(data) == 2 and "nodes" in data[1]):
        sys.exit(f"{path}: not an Escher map ([header, body])")
    return data


def bbox(B):
    """Bounding box of everything drawn (nodes, labels, bezier handles, text)."""
    xs, ys = [], []
    def add(x, y): xs.append(x); ys.append(y)
    for n in B["nodes"].values():
        add(n["x"], n["y"])
        if "label_x" in n: add(n["label_x"], n["label_y"])
    for r in B["reactions"].values():
        add(r["label_x"], r["label_y"])
        for s in r["segments"].values():
            for p in ("b1", "b2"):
                if s.get(p): add(s[p]["x"], s[p]["y"])
    for t in B["text_labels"].values(): add(t["x"], t["y"])
    return min(xs), min(ys), max(xs), max(ys)


def shift(B, dx, dy):
    for n in B["nodes"].values():
        n["x"] += dx; n["y"] += dy
        if "label_x" in n: n["label_x"] += dx; n["label_y"] += dy
    for r in B["reactions"].values():
        r["label_x"] += dx; r["label_y"] += dy
        for s in r["segments"].values():
            for p in ("b1", "b2"):
                if s.get(p): s[p]["x"] += dx; s[p]["y"] += dy
    for t in B["text_labels"].values(): t["x"] += dx; t["y"] += dy


def primaries(B):
    d = {}
    for n in B["nodes"].values():
        if prim(n): d.setdefault(n["bigg_id"], n)
    return d


def absorb(hub, B, collapse, only=None):
    """Renumber B's IDs, optionally collapse shared primaries, merge into hub."""
    n_off = max(mx(hub["nodes"]), mx(B["nodes"])) + 1
    r_off = max(mx(hub["reactions"]), mx(B["reactions"])) + 1
    l_off = max(mx(hub["text_labels"]), mx(B["text_labels"])) + 1
    s_off = max((int(k) for r in hub["reactions"].values() for k in r["segments"]), default=-1) + 1
    nid = lambda k: str(int(k) + n_off)
    nodes = {nid(k): v for k, v in B["nodes"].items()}
    rxns = {}
    for k, r in B["reactions"].items():
        for s in r["segments"].values():
            s["from_node_id"], s["to_node_id"] = nid(s["from_node_id"]), nid(s["to_node_id"])
        r["segments"] = {str(int(sk) + s_off): sv for sk, sv in r["segments"].items()}
        rxns[str(int(k) + r_off)] = r
    collapsed = set()
    if collapse:
        hp = {}
        for k, n in hub["nodes"].items():
            if prim(n): hp.setdefault(n["bigg_id"], k)
        remap = {k: hp[n["bigg_id"]] for k, n in nodes.items()
                 if prim(n) and n["bigg_id"] in hp and (only is None or n["bigg_id"] in only)}
        for r in rxns.values():
            for s in r["segments"].values():
                touched = s["from_node_id"] in remap or s["to_node_id"] in remap
                s["from_node_id"] = remap.get(s["from_node_id"], s["from_node_id"])
                s["to_node_id"] = remap.get(s["to_node_id"], s["to_node_id"])
                if touched:                           # connector to a collapsed node: draw as a straight line
                    s["b1"] = s["b2"] = None
        collapsed = {nodes[k]["bigg_id"] for k in remap}
        for k in remap: del nodes[k]
    hub["nodes"].update(nodes)
    hub["reactions"].update(rxns)
    hub["text_labels"].update({str(int(k) + l_off): v for k, v in B["text_labels"].items()})
    return sorted(collapsed)


def place(hub, B, side, gap, anchors, stagger):
    """Move B to one side of hub. `anchors` = [(hub_node, B_node)] pairs used to
    line the maps up along the free axis (least-squares mean offset)."""
    hx0, hy0, hx1, hy1 = bbox(hub)
    bx0, by0, bx1, by1 = bbox(B)
    horiz = side in ("left", "right")
    if horiz:
        dx = hx1 + gap - bx0 if side == "right" else hx0 - gap - bx1
        dy = (sum(h["y"] - b["y"] for h, b in anchors) / len(anchors)) if anchors \
            else ((hy0 + hy1) / 2 - (by0 + by1) / 2)
    else:
        dy = hy1 + gap - by0 if side == "below" else hy0 - gap - by1
        dx = (sum(h["x"] - b["x"] for h, b in anchors) / len(anchors)) if anchors \
            else ((hx0 + hx1) / 2 - (bx0 + bx1) / 2)
    return dx, dy


def parse_bridge(spec):
    try:
        rid, eq = spec.split(":", 1)
        rev = "=" in eq
        a, b = eq.split("=" if rev else ">")
        return rid.strip(), a.strip(), b.strip(), rev
    except ValueError:
        sys.exit(f"bad --bridge '{spec}' (use ID:metA=metB or ID:metA>metB)")


def add_bridge(M, rid, a, b, reversible):
    P = primaries(M)
    for m in (a, b):
        if m not in P: sys.exit(f"bridge metabolite {m} not found as a primary node")
    ka = next(k for k, n in M["nodes"].items() if n is P[a])
    kb = next(k for k, n in M["nodes"].items() if n is P[b])
    na, nb = M["nodes"][ka], M["nodes"][kb]
    mx_, my_ = (na["x"] + nb["x"]) / 2, (na["y"] + nb["y"]) / 2
    mid = str(mx(M["nodes"]) + 1)
    M["nodes"][mid] = {"node_type": "midmarker", "x": mx_, "y": my_}
    so = max((int(k) for r in M["reactions"].values() for k in r["segments"]), default=-1) + 1
    M["reactions"][str(mx(M["reactions"]) + 1)] = {
        "name": rid, "bigg_id": rid, "reversibility": reversible,
        "label_x": mx_, "label_y": my_ - 40, "gene_reaction_rule": "", "genes": [],
        "metabolites": [{"coefficient": -1, "bigg_id": a}, {"coefficient": 1, "bigg_id": b}],
        "segments": {str(so): {"from_node_id": ka, "to_node_id": mid, "b1": None, "b2": None},
                     str(so + 1): {"from_node_id": mid, "to_node_id": kb, "b1": None, "b2": None}}}


def add_bridge_full(M, rid, name, sub, prod, stoich, reversible=True, gpr="", names=None):
    """Add a reaction between existing primary nodes `sub` -> `prod`, drawn the way Escher draws
    reactions (multimarker - midmarker - multimarker) with every other metabolite in `stoich`
    ({bigg_id: coefficient}) as a secondary node beside the line."""
    import math, re
    names = names or {}
    P = primaries(M)
    for m in (sub, prod):
        if m not in P: sys.exit(f"bridge metabolite {m} not found as a primary node")
    ka = next(k for k, n in M["nodes"].items() if n is P[sub]); kb = next(k for k, n in M["nodes"].items() if n is P[prod])
    A, Bn = M["nodes"][ka], M["nodes"][kb]
    dx, dy = Bn["x"] - A["x"], Bn["y"] - A["y"]; L = math.hypot(dx, dy) or 1.0
    ux, uy = dx / L, dy / L; nx, ny = -uy, ux
    cx, cy = (A["x"] + Bn["x"]) / 2, (A["y"] + Bn["y"]) / 2
    nid = [mx(M["nodes"]) + 1]
    def new_node(d):
        k = str(nid[0]); nid[0] += 1; M["nodes"][k] = d; return k
    ml = new_node({"node_type": "multimarker", "x": cx - 20 * ux, "y": cy - 20 * uy})
    mid = new_node({"node_type": "midmarker", "x": cx, "y": cy})
    mr = new_node({"node_type": "multimarker", "x": cx + 20 * ux, "y": cy + 20 * uy})
    so = [max((int(k) for r in M["reactions"].values() for k in r["segments"]), default=-1) + 1]
    segs = {}
    def seg(a, b):
        segs[str(so[0])] = {"from_node_id": a, "to_node_id": b, "b1": None, "b2": None}; so[0] += 1
    seg(mid, ml); seg(mr, mid); seg(ka, ml); seg(mr, kb)
    def secondary(m, ax, ay, k, along):
        off = 70 * (k // 2 + 1) * (1 if k % 2 == 0 else -1)
        x, y = ax + along * 40 * ux + nx * off, ay + along * 40 * uy + ny * off
        return new_node({"node_type": "metabolite", "x": x, "y": y, "bigg_id": m, "name": names.get(m, m),
                         "label_x": x + 15, "label_y": y - 15, "node_is_primary": False})
    others_s = [m for m, c in stoich.items() if c < 0 and m != sub]
    others_p = [m for m, c in stoich.items() if c > 0 and m != prod]
    for k, m in enumerate(others_s): seg(secondary(m, cx - 20 * ux, cy - 20 * uy, k, -1), ml)
    for k, m in enumerate(others_p): seg(mr, secondary(m, cx + 20 * ux, cy + 20 * uy, k, +1))
    genes = sorted({t for t in re.split(r"[\s()]+", gpr or "") if t and t.lower() not in ("and", "or")})
    M["reactions"][str(mx(M["reactions"]) + 1)] = {
        "name": name or rid, "bigg_id": rid, "reversibility": bool(reversible),
        "label_x": cx + 45 * nx, "label_y": cy + 45 * ny, "gene_reaction_rule": gpr or "",
        "genes": [{"name": "", "bigg_id": g} for g in genes],
        "metabolites": [{"bigg_id": m, "coefficient": c} for m, c in stoich.items()], "segments": segs}


def validate(M):
    ids = set(M["nodes"])
    bad = [s for r in M["reactions"].values() for s in r["segments"].values()
           if s["from_node_id"] not in ids or s["to_node_id"] not in ids]
    seg = [k for r in M["reactions"].values() for k in r["segments"]]
    if bad: sys.exit(f"{len(bad)} segments point at missing nodes")
    if len(seg) != len(set(seg)): sys.exit("duplicate segment IDs")


def merge_maps(hub_path, adds, bridges=(), collapse=True, gap=200, stagger=600, name=None):
    """adds = [(path, side), ...]; bridges = ['ID:a=b', ...]. Returns merged map."""
    hubj = copy.deepcopy(load(hub_path))
    H = hubj[1]
    plan = [parse_bridge(b) for b in bridges]
    for path, side in adds:
        B = copy.deepcopy(load(path))[1]
        hp, bp = primaries(H), primaries(B)
        shared = sorted(set(hp) & set(bp))
        anchors = [(hp[i], bp[i]) for i in shared]
        if not anchors:                       # nothing shared: use a bridge to line up
            for rid, a, b, _ in plan:
                for x, y in ((a, b), (b, a)):
                    if x in hp and y in bp:
                        anchors = [(dict(x=hp[x]["x"] - stagger, y=hp[x]["y"] - stagger), bp[y])]
        dx, dy = place(H, B, side, gap, anchors, stagger)
        shift(B, dx, dy)
        got = absorb(H, B, collapse)
        print(f"{path}: placed {side}, collapsed {got if got else 'nothing'}")
    for rid, a, b, rev in plan:
        add_bridge(H, rid, a, b, rev)
        print(f"bridge {rid}: {a} -> {b}")
    x0, y0, x1, y1 = bbox(H)
    H["canvas"] = {"x": x0 - 100, "y": y0 - 100, "width": x1 - x0 + 200, "height": y1 - y0 + 200}
    hubj[0]["map_name"] = name or hubj[0].get("map_name", "merged")
    validate(H)
    return hubj


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hub", required=True)
    ap.add_argument("--add", action="append", default=[], metavar="FILE:SIDE")
    ap.add_argument("--bridge", action="append", default=[])
    ap.add_argument("--no-collapse", action="store_true")
    ap.add_argument("--gap", type=float, default=200)
    ap.add_argument("--stagger", type=float, default=600)
    ap.add_argument("--name")
    ap.add_argument("-o", "--output", default="merged.json")
    a = ap.parse_args()
    adds = []
    for s in a.add:
        path, _, side = s.rpartition(":")
        if side not in ("left", "right", "above", "below"):
            sys.exit(f"--add {s}: SIDE must be left|right|above|below")
        adds.append((path, side))
    M = merge_maps(a.hub, adds, a.bridge, not a.no_collapse, a.gap, a.stagger, a.name)
    os.makedirs(os.path.dirname(os.path.abspath(a.output)), exist_ok=True)
    with open(a.output, "w") as fh:
        json.dump(M, fh)
    print(f"wrote {a.output}: {len(M[1]['reactions'])} reactions, {len(M[1]['nodes'])} nodes")

if __name__ == "__main__":
    main()
