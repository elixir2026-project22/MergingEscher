#!/usr/bin/env python3
"""
escher_merge_auto.py - assess a set of Escher maps for compatibility, then merge them
systematically (stdlib only; needs escher_merge.py in the same folder).

  # maps can be files, FOLDERS (searched recursively, so disease sub-folders are fine) or @list.txt
  python escher_merge_auto.py "C:/path/to/JSON files" --report-only

  # 1) just look: what links what, what conflicts, what order would be used
  python escher_merge_auto.py maps/*.json --report-only

  # 2) merge. Hub = best-connected map; others join in order of overlap.
  python escher_merge_auto.py maps/*.json -o merged.json

  # 3) also let a COBRA model (JSON) supply reactions that bridge unconnected maps
  python escher_merge_auto.py maps/*.json --model model.json -o merged.json

Options
  --hub FILE                  force the hub map
  --model FILE                COBRA JSON model; used to find bridging reactions
  --drop-duplicate-reactions  if a reaction is already in the merged map, remove it from
                              the map being added (and prune nodes it leaves orphaned)
  --min-shared N              overlap needed to count two maps as linked (default 1)
  --no-collapse, --gap, --stagger, --name, -o   as in escher_merge.py

Rules used
  * Two maps are linked when they share >= N PRIMARY metabolite bigg_ids
    (secondary nodes such as ATP/H2O are drawn per reaction and are ignored).
  * Maps are added greedily: always the one with the most overlap with what is already merged.
  * Each map goes on the least-used side of the merged map (right, left, above, below),
    lined up on its shared metabolites.
  * A map that shares nothing is joined by a bridging reaction from --model, but ONLY
    reactions with exactly two metabolites (a clean A <=> B line). Anything more complex
    is listed as a suggestion, not drawn.
"""
import argparse, copy, itertools, json, os, re, sys
from collections import defaultdict
import escher_merge as em
import escher_layout as L
import escher_vmh as V

# Windows consoles (cp1252) cannot print some characters found in file names, e.g. a
# non-breaking hyphen. Print them as \uXXXX escapes instead of crashing.
for _s in (sys.stdout, sys.stderr):
    try: _s.reconfigure(errors="backslashreplace")
    except Exception: pass

SIDES = ["right", "left", "above", "below"]
COMPS = "cmxergnli"                                              # Recon-style compartment codes
norm = lambda m: re.sub(r"_([%s])$" % COMPS, r"[\1]", m)         # g6p_c -> g6p[c]
unnorm = lambda m: re.sub(r"\[([%s])\]$" % COMPS, r"_\1", m)      # g6p[c] -> g6p_c
base = lambda m: re.sub(r"\[[^\]]*\]$", "", norm(m))           # g6p[c] -> g6p
comp = lambda m: (re.search(r"\[([^\]]*)\]$", norm(m)) or [None, ""])[1]


def expand(args, skip=()):
    """Files stay as given; folders are searched recursively for *.json. Anything that is
    not an Escher map ([header, body] with nodes/reactions) is skipped with a note."""
    found = []
    for a in args:
        if os.path.isdir(a):
            for root, _, files in os.walk(a):
                found += [os.path.join(root, f) for f in sorted(files) if f.lower().endswith(".json")]
        elif a.startswith("@"):                      # @list.txt : one path per line
            with open(a[1:]) as fh:
                found += [l.strip().strip('"') for l in fh if l.strip()]
        else:
            found.append(a)
    ok, seen = [], set()
    for p in found:
        full = os.path.abspath(p)
        if full in seen or full in skip: continue
        if os.path.basename(p).lower().startswith("merged"):
            print(f"skipped (looks like a previous merge output): {p}"); continue
        seen.add(full)
        try:
            with open(p, encoding="utf-8-sig") as fh:
                d = json.load(fh)
            assert isinstance(d, list) and len(d) == 2 and "nodes" in d[1] and "reactions" in d[1]
            ok.append(p)
        except Exception:
            print(f"skipped (not an Escher map): {p}")
    return ok


def canonicalise(mapjson, style):
    """Rewrite metabolite IDs to one style so g6p_c and g6p[c] are recognised as the same."""
    f = {"bracket": norm, "underscore": unnorm}.get(style)
    if not f: return
    B = mapjson[1]
    for n in B["nodes"].values():
        if n["node_type"] == "metabolite": n["bigg_id"] = f(n["bigg_id"])
    for r in B["reactions"].values():
        for m in r["metabolites"]: m["bigg_id"] = f(m["bigg_id"])


class MapInfo:
    id_style = "bracket"
    def __init__(self, path):
        self.path = path
        # parent folder + file name, so maps with the same file name in different folders stay distinct
        self.name = os.path.join(os.path.basename(os.path.dirname(os.path.abspath(path))), os.path.basename(path))
        self.json = em.load(path)
        canonicalise(self.json, MapInfo.id_style)
        B = self.json[1]
        self.prim = set(em.primaries(B))
        self.rxn = {r["bigg_id"]: {m["bigg_id"]: m["coefficient"] for m in r["metabolites"]}
                    for r in B["reactions"].values()}
        self.all_mets = {n["bigg_id"] for n in B["nodes"].values() if n["node_type"] == "metabolite"}


def assess(maps, min_shared, verbose=False):
    """Return (links, issues). links[(i,j)] = shared primary ids."""
    links, issues = {}, []
    for i, j in itertools.combinations(range(len(maps)), 2):
        sh = sorted(maps[i].prim & maps[j].prim)
        if sh: links[(i, j)] = sh
    # reactions that occur in more than one map
    where = defaultdict(list)
    for k, m in enumerate(maps):
        for rid, mets in m.rxn.items(): where[rid].append(k)
    multi = {rid: ks for rid, ks in where.items() if len(ks) > 1}
    differ = {rid for rid, ks in multi.items() if any(maps[k].rxn[rid] != maps[ks[0]].rxn[rid] for k in ks)}
    if multi:
        same_copies = sum(1 for rid, ks in multi.items() for k in ks[1:] if maps[k].rxn[rid] == maps[ks[0]].rxn[rid])
        all_copies = sum(len(ks) - 1 for ks in multi.values())
        issues.append(("reactions", f"{len(multi)} reaction IDs occur in more than one map; {len(differ)} of them with "
                       f"different stoichiometry (e.g. different compartment/cofactors)"))
        issues.append(("reactions", f"--drop-duplicate-reactions would remove {all_copies} reaction cop{'y' if all_copies == 1 else 'ies'} "
                       f"({same_copies} identical, {all_copies - same_copies} with different stoichiometry); "
                       f"add --keep-differing to remove only the {same_copies} identical ones"))
        for rid in sorted(multi, key=lambda r: (r not in differ, r))[: (None if verbose else 25)]:
            issues.append(("reaction", f"{rid}{' (DIFFERS)' if rid in differ else ''}: " +
                           "; ".join(maps[k].name for k in multi[rid])))
        if not verbose and len(multi) > 25: issues.append(("reaction", f"... {len(multi)-25} more (use --verbose)"))
    # same metabolite appearing in several compartments across maps -> possible missing transport
    comps_of = defaultdict(lambda: defaultdict(set))
    for k, m in enumerate(maps):
        for x in m.prim: comps_of[base(x)][comp(x)].add(k)
    multi_c = {b: c for b, c in comps_of.items() if len(c) > 1}
    if multi_c:
        issues.append(("compartments", f"{len(multi_c)} metabolites occur in several compartments across maps "
                       f"(each compartment form is a separate node; transport reactions may be needed):"))
        for b in sorted(multi_c)[: (None if verbose else 25)]:
            issues.append(("compartment", f"{b}: " + ", ".join(f"[{c}] x{len(ks)}" for c, ks in sorted(multi_c[b].items()))))
        if not verbose and len(multi_c) > 25: issues.append(("compartment", f"... {len(multi_c)-25} more (use --verbose)"))
    for m in maps:
        bad = sorted(x for x in m.prim if not re.search(r"\[[^\]]+\]$", x) and not re.search(r"_[a-z]$", x))
        if bad and MapInfo.id_style != "none":
            issues.append(("id-format", f"{m.name}: primary ids with no recognisable compartment: {bad[:4]}"))
    return links, issues


def components(n, links, min_shared):
    parent = list(range(n))
    def f(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for (i, j), sh in links.items():
        if len(sh) >= min_shared: parent[f(i)] = f(j)
    comps = defaultdict(list)
    for i in range(n): comps[f(i)].append(i)
    return list(comps.values())


CURRENCY = set("h h2o atp adp pi ppi nad nadh nadp nadph coa co2 o2 fad fadh2 nh4 h2o2".split())


def load_model(model_path):
    """Read a COBRA/cobrapy-style JSON model. Returns {rxn_id: {mets, lb, gpr, name, subsystem}}
    with metabolite IDs rewritten to the same style as the maps. Metabolites may be
    {"g1p_c": -1, ...} (cobrapy) or [{"id": "g1p[c]", "coefficient": -1}, ...]."""
    with open(model_path, encoding="utf-8-sig") as fh:
        mod = json.load(fh)
    rxns = mod.get("reactions") if isinstance(mod, dict) else None
    if not rxns or not isinstance(rxns, list) or not isinstance(rxns[0], dict) or "metabolites" not in rxns[0]:
        keys = list(mod)[:12] if isinstance(mod, dict) else type(mod).__name__
        sys.exit(f"--model {model_path}: expected COBRA/cobrapy JSON with a 'reactions' list whose entries have "
                 f"'id' and 'metabolites'. Top-level keys found: {keys}")
    f = {"bracket": norm, "underscore": unnorm}.get(MapInfo.id_style, lambda x: x)
    out = {}
    for r in rxns:
        mets = r.get("metabolites", {})
        if isinstance(mets, dict) and "id" in mets: mets = [mets]
        if isinstance(mets, list):
            mets = {m.get("id") or m.get("bigg_id"): m.get("coefficient", m.get("coef")) for m in mets}
        rid = r.get("id") or r.get("bigg_id")
        if not rid: continue
        out[rid] = {"mets": {f(norm(k)): v for k, v in mets.items() if v is not None},
                    "lb": r.get("lower_bound", 0), "gpr": r.get("gene_reaction_rule", ""),
                    "name": r.get("name", ""), "subsystem": r.get("subsystem", "")}
    return out


def find_bridges(model, p1, p2, currency):
    """Model reactions that turn ONE non-currency substrate into ONE non-currency product, where one end
    is a primary metabolite of group 1 and the other of group 2. Simplest reactions first."""
    out = []
    for rid, r in model.items():
        main = {m: c for m, c in r["mets"].items() if base(m).lower() not in currency}
        subs = [m for m, c in main.items() if c < 0]; prods = [m for m, c in main.items() if c > 0]
        if len(subs) != 1 or len(prods) != 1: continue
        s_, p_ = subs[0], prods[0]
        if (s_ in p1 and p_ in p2) or (s_ in p2 and p_ in p1):
            out.append({"rid": rid, "sub": s_, "prod": p_, "rev": r["lb"] < 0, "mets": r["mets"],
                        "gpr": r["gpr"], "name": r["name"], "size": len(r["mets"])})
    return sorted(out, key=lambda d: (d["size"], d["rid"]))


def report_model_check(maps, model, verbose):
    """Compare each map reaction with the model's reaction of the same ID."""
    missing, differ = set(), []
    for m in maps:
        for rid, mets in m.rxn.items():
            if rid not in model: missing.add(rid); continue
            a_, b_ = set(mets), set(model[rid]["mets"])
            if a_ != b_: differ.append((rid, m.name, sorted(a_ - b_), sorted(b_ - a_)))
    print(f"\n== maps vs model == {len(missing)} map reaction ID(s) not in the model; "
          f"{len(differ)} with different metabolites")
    for rid, name, only_map, only_model in differ[: (None if verbose else 15)]:
        print(f"  {rid} in {name}: only in map {only_map}; only in model {only_model}")
    if not verbose and len(differ) > 15: print(f"  ... {len(differ)-15} more (use --verbose)")
    if missing: print(f"  not in model: {sorted(missing)[:15]}{' ...' if len(missing) > 15 else ''}")


def plan_order(maps, links, hub, min_shared):
    n = len(maps)
    ov = lambda i, j: len(links.get((min(i, j), max(i, j)), []))
    order, left = [hub], set(range(n)) - {hub}
    while left:
        best = max(left, key=lambda j: (sum(ov(i, j) for i in order), -j))
        order.append(best); left.discard(best)
    return order


def drop_dups(B, merged, identical_only=False):
    """Remove reactions from B that already exist (same ID) in the merged map. `merged` = {id: {met: coef}}.
    With identical_only, a reaction with the same ID but different stoichiometry is kept."""
    dup = []
    for k, r in B["reactions"].items():
        rid = r["bigg_id"]
        if rid in merged and (not identical_only or {m["bigg_id"]: m["coefficient"] for m in r["metabolites"]} == merged[rid]):
            dup.append(k)
    for k in dup: del B["reactions"][k]
    used = {x for r in B["reactions"].values() for s in r["segments"].values() for x in (s["from_node_id"], s["to_node_id"])}
    for k in [k for k in B["nodes"] if k not in used]: del B["nodes"][k]
    return len(dup)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("maps", nargs="+", help="map files, folders (searched recursively) or @list.txt")
    ap.add_argument("--hub"); ap.add_argument("--model")
    ap.add_argument("--currency", default="", help="extra comma-separated base IDs to ignore when matching bridging reactions "
                    "(default list: h h2o atp adp pi ppi nad nadh nadp nadph coa co2 o2 fad fadh2 nh4 h2o2)")
    ap.add_argument("--max-connector", type=float, default=600,
                    help="merge a shared metabolite only if its two copies end up within this distance; "
                         "otherwise both copies stay (linked by ID). 0 = always merge. (default 600)")
    ap.add_argument("--vmh-cache", metavar="FILE", help="JSON cache of VMH names/subsystems (read, and written with --vmh-online)")
    ap.add_argument("--vmh-online", action="store_true", help="look up missing names on vmh.life")
    ap.add_argument("--vmh-url", default=V.DEFAULT_URL, help="VMH API base URL (default %(default)s)")
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--drop-duplicate-reactions", action="store_true")
    ap.add_argument("--keep-differing", action="store_true",
                    help="with --drop-duplicate-reactions: only drop reactions whose stoichiometry is identical")
    ap.add_argument("--min-shared", type=int, default=1)
    ap.add_argument("--no-collapse", action="store_true")
    ap.add_argument("--id-style", choices=["bracket", "underscore", "none"], default="bracket",
                    help="rewrite metabolite IDs to g6p[c] (bracket, default), g6p_c (underscore) or leave as is")
    ap.add_argument("--exclude", action="append", default=[], metavar="TEXT",
                    help="skip maps whose path contains TEXT (case-insensitive, repeatable)")
    ap.add_argument("--skip-unlinked", action="store_true", help="leave out maps that share nothing with any other map")
    ap.add_argument("--layout", choices=["min-crossings", "sides"], default="min-crossings",
                    help="min-crossings (default): try orientations/positions and keep the one with fewest line crossings; "
                         "sides: simple placement on the right/left/above/below")
    ap.add_argument("--grid-step", type=float, default=150, help="spacing of candidate positions (min-crossings)")
    ap.add_argument("--radius", type=float, default=6000, help="how far from the ideal spot to look for a free position")
    ap.add_argument("--crossing-report", metavar="FILE", help="write the remaining crossing pairs to FILE")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--gap", type=float, default=200); ap.add_argument("--stagger", type=float, default=600)
    ap.add_argument("--name"); ap.add_argument("-o", "--output", default="merged.json")
    a = ap.parse_args()

    MapInfo.id_style = a.id_style
    paths = expand(a.maps, skip={os.path.abspath(a.output)})
    for t in a.exclude:
        gone = [p for p in paths if t.lower() in p.lower()]
        for p in gone: print(f"excluded: {p}")
        paths = [p for p in paths if p not in gone]
    if len(paths) < 2: sys.exit("need at least two Escher map files")
    maps = [MapInfo(p) for p in paths]
    n = len(maps)
    links, issues = assess(maps, a.min_shared, a.verbose)
    if a.skip_unlinked:
        linked = {x for k, v in links.items() if len(v) >= a.min_shared for x in k}
        for k, m in enumerate(maps):
            if k not in linked: print(f"skipping unlinked map: {m.name}")
        maps = [m for k, m in enumerate(maps) if k in linked]
        n = len(maps)
        links, issues = assess(maps, a.min_shared, a.verbose)

    print(f"== {n} maps ==")
    for m in maps: print(f"  {m.name}: {len(m.rxn)} reactions, {len(m.prim)} primary metabolites")
    print("\n== links (shared primary metabolites) ==")
    if not links: print("  none")
    for (i, j), sh in sorted(links.items(), key=lambda kv: -len(kv[1])):
        print(f"  {maps[i].name} <-> {maps[j].name}: {len(sh)}  {sh[:8]}{'...' if len(sh) > 8 else ''}")
    comps = components(n, links, a.min_shared)
    print(f"\n== connectivity == {len(comps)} group(s)")
    for c in comps: print("  ", [maps[i].name for i in c])
    if issues:
        print("\n== issues ==")
        for kind, msg in issues: print(f"  [{kind}] {msg}")

    deg = lambda i: sum(len(v) for (x, y), v in links.items() if i in (x, y))
    hub = next((i for i, m in enumerate(maps) if os.path.abspath(m.path) == os.path.abspath(a.hub)), None) if a.hub else max(range(n), key=deg)
    if hub is None: sys.exit(f"--hub {a.hub} is not among the maps")
    order = plan_order(maps, links, hub, a.min_shared)
    print(f"\n== plan == hub: {maps[hub].name}; order: {[maps[i].name for i in order]}")

    # bridge candidates between groups
    model = load_model(a.model) if a.model else {}
    if model: report_model_check(maps, model, a.verbose)
    vmh = V.VMH(a.vmh_cache, a.vmh_online, a.vmh_url) if (a.vmh_cache or a.vmh_online) else None
    currency = CURRENCY | {c.strip().lower() for c in a.currency.split(",") if c.strip()}
    chosen, binfo = [], {}
    if len(comps) > 1:
        print("\n== bridging between unconnected groups ==")
        gname = lambda g: maps[comps[g][0]].name
        if not model:
            print("  (give --model <COBRA json> to search for bridging reactions)")
        else:
            gp = [set().union(*(maps[i].prim for i in c)) for c in comps]
            cands = []
            for g1, g2 in itertools.combinations(range(len(comps)), 2):
                f = find_bridges(model, gp[g1], gp[g2], currency)
                if f: cands.append((f[0]["size"], g1, g2, f))
            parent = list(range(len(comps)))
            def find(x):
                while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
                return x
            for size, g1, g2, f in sorted(cands, key=lambda t: t[:3]):
                if find(g1) == find(g2): continue          # already connected: no redundant bridges
                parent[find(g1)] = find(g2)
                c = f[0]; chosen.append((c["rid"], c["sub"], c["prod"], c["rev"])); binfo[c["rid"]] = c
                print(f"  {gname(g1)} <-> {gname(g2)}: {c['rid']}  {c['sub']} {'<=>' if c['rev'] else '->'} {c['prod']}"
                      f"  ({c['size']} metabolites)")
            left = len({find(i) for i in range(len(comps))})
            print(f"  {len(chosen)} bridging reaction(s) selected; {left} connected group(s) remain"
                  + ("" if left == 1 else " (no model reaction turns one non-currency substrate into one product between them)"))
    if a.report_only:
        return

    # ---- merge ----
    hubj = copy.deepcopy(maps[hub].json); H = hubj[1]
    used = defaultdict(int)
    anchors_for_unlinked = chosen[:]
    placed = [em.bbox(H)]
    dropped_total = 0
    for idx in order[1:]:
        B = copy.deepcopy(maps[idx].json)[1]
        if a.drop_duplicate_reactions:
            have = {}
            for r in H["reactions"].values():
                have.setdefault(r["bigg_id"], {m["bigg_id"]: m["coefficient"] for m in r["metabolites"]})
            k = drop_dups(B, have, a.keep_differing)
            if k: print(f"{maps[idx].name}: dropped {k} duplicate reaction(s)")
            dropped_total += k
        hp, bp = em.primaries(H), em.primaries(B)
        sh = sorted(set(hp) & set(bp))
        desc = None; only = None
        if a.layout == "min-crossings":
            hid, bid = {}, {}
            for k, n in H["nodes"].items():
                if em.prim(n): hid.setdefault(n["bigg_id"], k)
            for k, n in B["nodes"].items():
                if em.prim(n): bid.setdefault(n["bigg_id"], k)
            collapse_map = {} if a.no_collapse else {k: hid[n["bigg_id"]] for k, n in B["nodes"].items()
                                                     if em.prim(n) and n["bigg_id"] in hid}
            pairs = [(hid[x], bid[x]) for x in sh]
            bridges = []
            if not pairs:
                for rid, x, y, rev in chosen:
                    for p, q in ((x, y), (y, x)):
                        if p in hid and q in bid: bridges.append((hid[p], bid[q]))
            res = L.place_min_crossings(H, B, placed, pairs, bridges, collapse_map, a.gap, a.grid_step, a.radius,
                                        max_connector=a.max_connector)
            if res:
                op, tx, ty, info = res
                L.transform(B, op); em.shift(B, tx, ty)
                only = {B["nodes"][k]["bigg_id"] for k in info["collapse_keys"]}
                kept = sorted({n["bigg_id"] for k, n in B["nodes"].items() if k in collapse_map} - only)
                desc = f"{op}, {info['crossings']} new crossing(s)" + (f", not merged (too far): {kept}" if kept else "")
        if desc is None:                                   # simple side placement (also the fallback)
            anchors = [(hp[i], bp[i]) for i in sh]
            if not anchors:
                for rid, x, y, rev in anchors_for_unlinked:
                    for p, q in ((x, y), (y, x)):
                        if p in hp and q in bp:
                            anchors = [({"x": hp[p]["x"] - a.stagger, "y": hp[p]["y"] - a.stagger}, bp[q])]
            side = min(SIDES, key=lambda s: (used[s], SIDES.index(s))); used[side] += 1
            dx, dy = em.place(H, B, side, a.gap, anchors, a.stagger)
            em.shift(B, dx, dy); desc = side
        placed.append(em.bbox(B))
        got = em.absorb(H, B, not a.no_collapse, only)
        print(f"added {maps[idx].name}: {desc}, collapsed {len(got)} -> {got[:6]}")
    for rid, x, y, rev in chosen:
        c = binfo[rid]
        try:
            names = {m: (vmh.metabolite_name(m) if vmh else m) for m in c["mets"]}
            rname = ((vmh.reaction(rid) or {}).get("name") if vmh else None) or c["name"] or rid
            em.add_bridge_full(H, rid, rname, c["sub"], c["prod"], c["mets"], c["rev"], c["gpr"], names)
            print(f"bridge {rid}: {c['sub']} -> {c['prod']} (+{len(c['mets']) - 2} other metabolites drawn)")
        except SystemExit as e:
            print(f"bridge {rid} skipped: {e}")
    if vmh: vmh.save()

    if a.drop_duplicate_reactions: print(f"\nduplicate reactions dropped in total: {dropped_total}")
    pairs_found = []
    total = L.count_crossings(H, pairs_found)
    inside = sum(L.count_crossings(copy.deepcopy(maps[i].json)[1]) for i in order)
    print(f"\nline crossings in merged map: {total} (already present inside the individual maps: {inside}; "
          f"approximate, straight-line)")
    if a.crossing_report:
        with open(a.crossing_report, "w", encoding="utf-8") as fh:
            fh.write("reaction_a\treaction_b\n")
            seenp = set()
            for p, q in pairs_found:
                key = tuple(sorted((p, q)))
                if key in seenp or p == q: continue
                seenp.add(key); fh.write(f"{p}\t{q}\n")
        print(f"crossing pairs written to {a.crossing_report}")
    x0, y0, x1, y1 = em.bbox(H)
    H["canvas"] = {"x": x0 - 100, "y": y0 - 100, "width": x1 - x0 + 200, "height": y1 - y0 + 200}
    hubj[0]["map_name"] = a.name or "merged_" + "_".join(os.path.splitext(maps[i].name)[0] for i in order)[:80]
    em.validate(H)
    outdir = os.path.dirname(os.path.abspath(a.output))
    os.makedirs(outdir, exist_ok=True)               # create the output folder if it is missing
    with open(a.output, "w") as fh:
        json.dump(hubj, fh)
    print(f"\nwrote {a.output}: {len(H['reactions'])} reactions, {len(H['nodes'])} nodes")

if __name__ == "__main__":
    main()
