"""Crossing-aware placement of Escher maps (used by escher_merge_auto.py).

Every segment is treated as a straight line between its two nodes. For each map being
added we try the 8 orientations (rotate/mirror) and a set of free positions near the
metabolites it shares with the merged map, reject any position whose bounding box overlaps
a map already placed, and keep the one that creates the fewest line crossings (then the
shortest connecting lines)."""
import copy, math
from collections import defaultdict
import escher_merge as em

OPS = {"id": lambda x, y: (x, y), "flipx": lambda x, y: (-x, y), "flipy": lambda x, y: (x, -y),
       "rot180": lambda x, y: (-x, -y), "rot90": lambda x, y: (-y, x), "rot270": lambda x, y: (y, -x),
       "transpose": lambda x, y: (y, x), "antitranspose": lambda x, y: (-y, -x)}


def transform(B, op):
    f = OPS[op]
    if op == "id": return
    for n in B["nodes"].values():
        n["x"], n["y"] = f(n["x"], n["y"])
        if "label_x" in n: n["label_x"], n["label_y"] = f(n["label_x"], n["label_y"])
    for r in B["reactions"].values():
        r["label_x"], r["label_y"] = f(r["label_x"], r["label_y"])
        for s in r["segments"].values():
            for p in ("b1", "b2"):
                if s.get(p): s[p]["x"], s[p]["y"] = f(s[p]["x"], s[p]["y"])
    for t in B["text_labels"].values(): t["x"], t["y"] = f(t["x"], t["y"])


# ---------------------------------------------------------------- geometry
def _orient(ax, ay, bx, by, cx, cy):
    v = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
    return 0 if abs(v) < 1e-9 else (1 if v > 0 else -1)

def _on(ax, ay, bx, by, cx, cy):
    return min(ax, bx) - 1e-9 <= cx <= max(ax, bx) + 1e-9 and min(ay, by) - 1e-9 <= cy <= max(ay, by) + 1e-9

def intersect(a, b, c, d):
    o1 = _orient(*a, *b, *c); o2 = _orient(*a, *b, *d); o3 = _orient(*c, *d, *a); o4 = _orient(*c, *d, *b)
    if o1 != o2 and o3 != o4: return True
    return ((o1 == 0 and _on(*a, *b, *c)) or (o2 == 0 and _on(*a, *b, *d)) or
            (o3 == 0 and _on(*c, *d, *a)) or (o4 == 0 and _on(*c, *d, *b)))


class SegIndex:
    def __init__(self, cell=400):
        self.cell, self.cells, self.segs = cell, defaultdict(list), []
    def _cells(self, x1, y1, x2, y2):
        c = self.cell
        xa, xb = sorted((int(math.floor(x1 / c)), int(math.floor(x2 / c))))
        ya, yb = sorted((int(math.floor(y1 / c)), int(math.floor(y2 / c))))
        return [(i, j) for i in range(xa, xb + 1) for j in range(ya, yb + 1)]
    def add(self, x1, y1, x2, y2, ia, ib, tag=None):
        i = len(self.segs); self.segs.append((x1, y1, x2, y2, ia, ib, tag))
        for c in self._cells(x1, y1, x2, y2): self.cells[c].append(i)
    def query(self, x1, y1, x2, y2, ia, ib, hits=None):
        seen, n = set(), 0
        for c in self._cells(x1, y1, x2, y2):
            for i in self.cells.get(c, ()):
                if i in seen: continue
                seen.add(i)
                sx1, sy1, sx2, sy2, ja, jb, tag = self.segs[i]
                if ia == ja or ia == jb or ib == ja or ib == jb: continue          # share a node: touching
                if max(sx1, sx2) < min(x1, x2) or min(sx1, sx2) > max(x1, x2) or \
                   max(sy1, sy2) < min(y1, y2) or min(sy1, sy2) > max(y1, y2): continue
                if intersect((x1, y1), (x2, y2), (sx1, sy1), (sx2, sy2)):
                    n += 1
                    if hits is not None: hits.append(tag)
        return n


def map_segments(M, prefix=""):
    N = M["nodes"]
    for r in M["reactions"].values():
        for s in r["segments"].values():
            a, b = N[s["from_node_id"]], N[s["to_node_id"]]
            yield (a["x"], a["y"], b["x"], b["y"], prefix + s["from_node_id"], prefix + s["to_node_id"], r["bigg_id"])


def build_index(M):
    idx = SegIndex()
    for sg in map_segments(M, "h"): idx.add(*sg)
    return idx


def count_crossings(M, collect=None):
    """Number of crossing pairs among a map's segments (straight-line approximation)."""
    idx = build_index(M); total = 0
    for x1, y1, x2, y2, ia, ib, tag in idx.segs:
        hits = [] if collect is not None else None
        k = idx.query(x1, y1, x2, y2, ia, ib, hits)
        total += k
        if collect is not None:
            collect += [(tag, h) for h in hits]
    return total // 2


# ---------------------------------------------------------------- placement
def _overlap(b, c, pad):
    return not (b[2] + pad < c[0] or c[2] + pad < b[0] or b[3] + pad < c[1] or c[3] + pad < b[1])


def _offsets(step, radius):
    n = int(radius // step); pts = [(i * step, j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]
    pts.sort(key=lambda p: (p[0] ** 2 + p[1] ** 2, p))
    return pts


def place_min_crossings(H, B, placed, pairs, bridges, collapse_map, gap=200, step=150, radius=6000, topk=4,
                        max_connector=600):
    """Choose orientation + translation for B (not modified here).
    pairs / bridges : [(hub_node_id, B_node_id)]  shared metabolites / bridging-reaction ends
    collapse_map    : {B_node_id: hub_node_id} nodes of B that would be merged into the hub
    placed          : bounding boxes of maps already placed
    max_connector   : a shared node is only merged when the two copies end up this close
                      (0 = always merge); otherwise both copies stay and are linked by ID only.
    Cost = 1000 per crossing + 200 per shared metabolite left unmerged + connector length/50
           + how far connector lines are from horizontal/vertical + small distance/orientation terms.
    returns (op, tx, ty, info) with info = {"crossings", "collapse_keys"}"""
    HN = H["nodes"]; idx = build_index(H)
    hx0, hy0, hx1, hy1 = em.bbox(H)
    radius = max(radius, 0.6 * max(hx1 - hx0, hy1 - hy0))
    offs = _offsets(step, radius)
    anchored = bool(pairs or bridges)
    best = None
    for op in (OPS if anchored else ["id"]):
        Bt = copy.deepcopy(B); transform(Bt, op); BN = Bt["nodes"]
        bx0, by0, bx1, by1 = em.bbox(Bt)
        guide = pairs + bridges
        if guide:
            tx0 = sum(HN[h]["x"] for h, b in guide) / len(guide) - sum(BN[b]["x"] for h, b in guide) / len(guide)
            ty0 = sum(HN[h]["y"] for h, b in guide) / len(guide) - sum(BN[b]["y"] for h, b in guide) / len(guide)
        else:
            tx0 = (hx0 + hx1) / 2 - (bx0 + bx1) / 2; ty0 = (hy0 + hy1) / 2 - (by0 + by1) / 2
        segs = [(s["from_node_id"], s["to_node_id"]) for r in Bt["reactions"].values() for s in r["segments"].values()]
        valid = 0
        for dx, dy in offs:
            tx, ty = tx0 + dx, ty0 + dy
            box = (bx0 + tx, by0 + ty, bx1 + tx, by1 + ty)
            if any(_overlap(box, c, gap) for c in placed): continue
            valid += 1
            # which shared nodes are close enough to merge at this position?
            eff = {}
            for k, h in collapse_map.items():
                d = math.hypot(HN[h]["x"] - (BN[k]["x"] + tx), HN[h]["y"] - (BN[k]["y"] + ty))
                if not max_connector or d <= max_connector: eff[k] = h
            if collapse_map and not eff:                       # always merge at least the closest shared node
                k0 = min(collapse_map, key=lambda k: math.hypot(HN[collapse_map[k]]["x"] - (BN[k]["x"] + tx),
                                                                   HN[collapse_map[k]]["y"] - (BN[k]["y"] + ty)))
                eff = {k: h for k, h in collapse_map.items() if BN[k]["bigg_id"] == BN[k0]["bigg_id"]}
            unmerged = len({h for k, h in collapse_map.items() if k not in eff})
            def pos(k):
                if k in eff: return HN[eff[k]]["x"], HN[eff[k]]["y"], "h" + eff[k]
                return BN[k]["x"] + tx, BN[k]["y"] + ty, "b" + k
            cross, length, skew = 0, 0.0, 0.0
            for a, b in segs:
                ax, ay, ia = pos(a); bx, by, ib = pos(b)
                cross += idx.query(ax, ay, bx, by, ia, ib)
                if a in eff or b in eff:                       # connector to a merged node
                    length += math.hypot(ax - bx, ay - by); skew += min(abs(ax - bx), abs(ay - by))
            for h, bk in bridges:
                bxp, byp, _ = pos(bk)
                cross += idx.query(HN[h]["x"], HN[h]["y"], bxp, byp, "h" + h, "b" + bk)
                length += math.hypot(HN[h]["x"] - bxp, HN[h]["y"] - byp)
                skew += min(abs(HN[h]["x"] - bxp), abs(HN[h]["y"] - byp))
            if not collapse_map:
                for h, bk in pairs: length += math.hypot(HN[h]["x"] - (BN[bk]["x"] + tx), HN[h]["y"] - (BN[bk]["y"] + ty))
            cost = (1000 * cross + 200 * unmerged + length / 50 + skew / 30 + (0 if op == "id" else 5)
                    + math.hypot(dx, dy) / 200)
            if best is None or cost < best[0]: best = (cost, op, tx, ty, cross, set(eff))
            if valid >= topk: break
    if best is None: return None
    return best[1], best[2], best[3], {"crossings": best[4], "collapse_keys": best[5]}
