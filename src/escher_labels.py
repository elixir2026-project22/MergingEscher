"""Label handling for merged Escher maps (used by escher_merge_auto.py).

  drop_text_labels(map)   remove the free-text annotations (gene / disease names)
  spread_map(map, f)      scale distances between nodes by f, keeping every label's offset from its node
  declutter(H, ...)       move metabolite and reaction labels so they do not overlap each other,
                          nodes or lines, staying as close to their node/reaction as possible

Sizes are estimates (Escher draws metabolite labels at about 20 px and reaction labels about 30 px;
an average character is ~0.54 of the font size wide). Calibrated on your maps: a centred label has
label_x = node.x - 0.54*20*len(text)/2. Adjust with the --label-font / --reaction-font options.
"""
import math
from collections import defaultdict
import escher_layout as L


# ------------------------------------------------------------ simple edits
def drop_text_labels(M):
    M[1]["text_labels"] = {}


def spread_map(M, f):
    """Scale all node positions (and curve handles) by f; labels keep their offset from their node/reaction."""
    if f == 1: return
    B = M[1]; N = B["nodes"]
    for r in B["reactions"].values():                       # reaction label offset relative to its midmarker
        mid = next((N[s[e]] for s in r["segments"].values() for e in ("from_node_id", "to_node_id")
                    if N[s[e]]["node_type"] == "midmarker"), None)
        if mid is not None:
            r["label_x"] = mid["x"] * f + (r["label_x"] - mid["x"]); r["label_y"] = mid["y"] * f + (r["label_y"] - mid["y"])
        else:
            r["label_x"] *= f; r["label_y"] *= f
        for s in r["segments"].values():
            for p in ("b1", "b2"):
                if s.get(p): s[p]["x"] *= f; s[p]["y"] *= f
    for n in N.values():
        ox, oy = n["x"], n["y"]
        n["x"], n["y"] = ox * f, oy * f
        if "label_x" in n: n["label_x"] += n["x"] - ox; n["label_y"] += n["y"] - oy
    for t in B["text_labels"].values(): t["x"] *= f; t["y"] *= f


# ------------------------------------------------------------ geometry helpers
def _seg_hits_rect(x1, y1, x2, y2, r):
    if max(x1, x2) < r[0] or min(x1, x2) > r[2] or max(y1, y2) < r[1] or min(y1, y2) > r[3]: return False
    if r[0] <= x1 <= r[2] and r[1] <= y1 <= r[3]: return True
    if r[0] <= x2 <= r[2] and r[1] <= y2 <= r[3]: return True
    a, b = (x1, y1), (x2, y2)
    corners = [(r[0], r[1]), (r[2], r[1]), (r[2], r[3]), (r[0], r[3])]
    return any(L.intersect(a, b, corners[i], corners[(i + 1) % 4]) for i in range(4))

def _ov(a, b):
    return not (a[2] <= b[0] or b[2] <= a[0] or a[3] <= b[1] or b[3] <= a[1])

class RectGrid:
    def __init__(self, cell=200): self.cell, self.cells, self.items = cell, defaultdict(list), []
    def _cs(self, r):
        c = self.cell
        return [(i, j) for i in range(int(math.floor(r[0] / c)), int(math.floor(r[2] / c)) + 1)
                for j in range(int(math.floor(r[1] / c)), int(math.floor(r[3] / c)) + 1)]
    def add(self, rect, tag=None):
        i = len(self.items); self.items.append((rect, tag))
        for c in self._cs(rect): self.cells[c].append(i)
        return i
    def hits(self, rect, skip=None):
        seen, out = set(), []
        for c in self._cs(rect):
            for i in self.cells.get(c, ()):
                if i in seen: continue
                seen.add(i); r, tag = self.items[i]
                if tag != skip and _ov(rect, r): out.append(tag)
        return out


# ------------------------------------------------------------ declutter
def declutter(H, label_field="bigg_id", met_font=20, sec_font=20, rxn_font=30, cw=0.54, verbose=False):
    N = H["nodes"]
    segidx = L.build_index(H)

    def seg_hits(rect, skip_node=None):
        seen, n = set(), 0
        for c in segidx._cells(rect[0], rect[1], rect[2], rect[3]):
            for i in segidx.cells.get(c, ()):
                if i in seen: continue
                seen.add(i); x1, y1, x2, y2, ia, ib, tag = segidx.segs[i]
                if _seg_hits_rect(x1, y1, x2, y2, rect): n += 1
        return n

    node_grid = RectGrid()
    for k, n in N.items():
        r = 20 if (n["node_type"] == "metabolite" and n.get("node_is_primary")) else 10 if n["node_type"] == "metabolite" else 8
        node_grid.add((n["x"] - r, n["y"] - r, n["x"] + r, n["y"] + r), ("n", k))

    labels = []                                              # one entry per label
    for k, n in N.items():
        if n["node_type"] != "metabolite" or "label_x" not in n: continue
        txt = str(n.get("name") if label_field == "name" and n.get("name") else n.get("bigg_id", ""))
        prim = bool(n.get("node_is_primary"))
        labels.append({"id": ("n", k), "obj": n, "anchor": (n["x"], n["y"]), "r": 20 if prim else 10,
                       "size": met_font if prim else sec_font, "text": txt, "prio": 0 if prim else 2})
    for rk, r in H["reactions"].items():
        mid = next((N[s[e]] for s in r["segments"].values() for e in ("from_node_id", "to_node_id")
                    if N[s[e]]["node_type"] == "midmarker"), None)
        if mid is None: continue
        txt = str(r.get("name") if label_field == "name" and r.get("name") else r["bigg_id"])
        labels.append({"id": ("r", rk), "obj": r, "anchor": (mid["x"], mid["y"]), "r": 8, "size": rxn_font,
                       "text": txt, "prio": 1, "own": ("n", next(k for k, v in N.items() if v is mid))})
    for lb in labels:
        lb["w"] = cw * lb["size"] * max(1, len(lb["text"])); lb["h"] = 1.05 * lb["size"]
        lb.setdefault("own", lb["id"])

    def rect_at(lb, lx, ly): return (lx, ly - 0.8 * lb["size"], lx + lb["w"], ly + 0.25 * lb["size"])
    def cur_rect(lb): return rect_at(lb, lb["obj"]["label_x"], lb["obj"]["label_y"])

    def candidates(lb):
        ax, ay = lb["anchor"]; w, h = lb["w"], lb["h"]
        for extra in (0, 25, 55):
            d = lb["r"] + 6 + extra
            for dx, dy in ((1, 0), (-1, 0), (0, -1), (0, 1), (1, -1), (-1, -1), (1, 1), (-1, 1)):
                left = ax + d if dx == 1 else ax - d - w if dx == -1 else ax - w / 2
                top = ay - d - h if dy == -1 else ay + d if dy == 1 else ay - h / 2
                yield left, top + 0.8 * lb["size"], math.hypot(left + w / 2 - ax, top + h / 2 - ay)

    placed = RectGrid()
    def parts(lb, rect):
        lab = len(placed.hits(rect, skip=lb["id"]))
        nod = len(node_grid.hits(rect, skip=lb["own"]))
        lin = seg_hits(rect)
        return lab, nod, lin
    def cost(p, dist): return 10 * p[0] + 8 * p[1] + 3 * p[2] + 0.02 * dist

    def measure():
        g = RectGrid(); rects = {}
        for lb in labels: rects[lb["id"]] = cur_rect(lb); g.add(rects[lb["id"]], lb["id"])
        ll = nn = ln = 0; bad = 0
        for lb in labels:
            r = rects[lb["id"]]
            a = len(g.hits(r, skip=lb["id"])); b = len(node_grid.hits(r, skip=lb["own"])); c = seg_hits(r)
            ll += a; nn += b; ln += c; bad += 1 if (a or b or c) else 0
        return {"labels": len(labels), "with_overlap": bad, "label_label": ll // 2, "over_nodes": nn, "over_lines": ln}

    before = measure()
    for lb in sorted(labels, key=lambda l: l["prio"]):
        cur = cur_rect(lb)
        pc = parts(lb, cur)
        best = (cost(pc, 0), lb["obj"]["label_x"], lb["obj"]["label_y"], cur)
        if pc != (0, 0, 0):                                  # keep a clean label where it is
            for lx, ly, dist in candidates(lb):
                r = rect_at(lb, lx, ly); c = cost(parts(lb, r), dist)
                if c < best[0] - 1e-9: best = (c, lx, ly, r)
        lb["obj"]["label_x"], lb["obj"]["label_y"] = best[1], best[2]
        placed.add(best[3], lb["id"])
    after = measure()
    return before, after
