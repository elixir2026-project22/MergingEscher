"""Optional lookup of readable names/formulas/subsystems from the Virtual Metabolic Human (vmh.life).

Offline by default: names come from a JSON cache file. With online=True missing entries are
requested from the VMH REST API and written back to the cache.
Expected API shape (search endpoints):
   {url}/reactions/?search=PGMT&format=json   -> {"results":[{"abbreviation","description","formula","subsystem",...}]}
   {url}/metabolites/?search=g6p&format=json  -> {"results":[{"abbreviation","fullName"|"description",...}]}
Field names are matched loosely; if VMH changes them, adjust _pick() below.
"""
import json, os, re, urllib.parse, urllib.request

DEFAULT_URL = "https://www.vmh.life/_api"
base = lambda m: re.sub(r"(\[[^\]]*\]|_[cmxergnli])$", "", m)


class VMH:
    def __init__(self, cache_path=None, online=False, url=DEFAULT_URL, timeout=15):
        self.path, self.online, self.url, self.timeout = cache_path, online, url.rstrip("/"), timeout
        self.cache = {"reactions": {}, "metabolites": {}}
        self.failed = False
        if cache_path and os.path.exists(cache_path):
            with open(cache_path, encoding="utf-8") as fh: self.cache.update(json.load(fh))

    def _fetch(self, kind, abbr):
        q = f"{self.url}/{kind}/?search={urllib.parse.quote(abbr)}&format=json&page_size=50"
        with urllib.request.urlopen(q, timeout=self.timeout) as r:
            data = json.loads(r.read().decode("utf-8"))
        items = data.get("results", data) if isinstance(data, dict) else data
        for it in items:
            if str(it.get("abbreviation", "")).lower() == abbr.lower():
                return {"name": it.get("description") or it.get("fullName") or it.get("name") or "",
                        "formula": it.get("formula", ""), "subsystem": it.get("subsystem", "")}
        return None

    def _get(self, kind, abbr):
        c = self.cache[kind]
        if abbr in c: return c[abbr]
        if not self.online or self.failed: return None
        try:
            c[abbr] = self._fetch(kind, abbr)
        except Exception as e:                      # no network / API changed: carry on without names
            self.failed = True
            print(f"VMH lookup failed ({e}); continuing without VMH names")
            return None
        return c[abbr]

    def reaction(self, rid): return self._get("reactions", rid)
    def metabolite(self, mid): return self._get("metabolites", base(mid))
    def metabolite_name(self, mid):
        x = self.metabolite(mid); return (x or {}).get("name") or mid

    def save(self):
        if self.path:
            os.makedirs(os.path.dirname(os.path.abspath(self.path)), exist_ok=True)
            with open(self.path, "w", encoding="utf-8") as fh: json.dump(self.cache, fh, indent=1)
