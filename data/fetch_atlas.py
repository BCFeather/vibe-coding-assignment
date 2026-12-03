#!/usr/bin/env python3
"""Build the GapMap dataset: how much of each protein has experimental coordinates.

Sources: UniProt REST (identity), PDBe (best_structures / polymer_coverage /
UniProt mapping), AlphaFold DB (confidence composition).
Everything is cached under /tmp/gapmap_cache so reruns are cheap.
"""
import hashlib
import json
import os
import sys
import time
import urllib.request
import urllib.error

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "atlas.json")
CACHE = "/tmp/gapmap_cache"
os.makedirs(CACHE, exist_ok=True)

UNIPROT = "https://rest.uniprot.org/uniprotkb/{}.json"
BEST = "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{}"
MAP = "https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{}"
COVER = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/{}"
AF = "https://alphafold.ebi.ac.uk/api/prediction/{}"

UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/121 Safari/537.36"

CURATED = [
    ("P37840", "disorder"), ("P10636", "disorder"), ("P42858", "disorder"),
    ("Q13148", "disorder"), ("P35637", "disorder"), ("P38936", "disorder"),
    ("Q16665", "disorder"), ("P01106", "disorder"), ("P09651", "disorder"),
    ("P04156", "disorder"), ("P10997", "disorder"),
    ("Q8WZ42", "large"), ("P11532", "large"), ("P38398", "large"),
    ("P51587", "large"), ("Q13315", "large"), ("P25054", "large"),
    ("P21359", "large"), ("Q15149", "large"), ("P21817", "large"),
    ("P15941", "large"), ("Q8WXI7", "large"), ("P98164", "large"), ("P04198", "disorder"),
    ("P13569", "membrane"), ("P07550", "membrane"), ("P00533", "membrane"),
    ("Q9BYF1", "membrane"), ("P0DTC2", "viral"), ("P04578", "viral"),
    ("P03452", "viral"), ("P04637", "disease"), ("P01116", "disease"),
    ("P15056", "disease"), ("P60484", "disease"), ("P00441", "disease"),
    ("P00519", "disease"), ("P04626", "disease"), ("P10275", "disease"),
    ("P03372", "disease"), ("P05067", "disease"), ("P10415", "disease"),
    ("P17600", "disease"),
    ("P61626", "folded"), ("P0CG48", "folded"), ("P42212", "folded"),
    ("P69905", "folded"), ("P68871", "folded"), ("P60709", "folded"),
    ("P07437", "folded"), ("P0DP23", "folded"), ("P01308", "folded"),
    ("P02768", "folded"), ("P02766", "folded"), ("P02545", "folded"),
]


def get(url, label=""):
    key = hashlib.md5(url.encode()).hexdigest()
    fp = os.path.join(CACHE, key + ".json")
    if os.path.exists(fp):
        try:
            with open(fp, encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            pass
    for attempt in range(2):
        t0 = time.time()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=25) as r:
                raw = r.read().decode("utf-8", "replace")
            data = json.loads(raw)
            with open(fp, "w", encoding="utf-8") as f:
                json.dump(data, f)
            print(f"    {label} {len(raw)//1024}K {time.time()-t0:.1f}s", flush=True)
            return data
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return None
            print(f"    {label} HTTP {e.code}", flush=True)
        except Exception as e:
            print(f"    {label} ERR {type(e).__name__} {time.time()-t0:.0f}s", flush=True)
        time.sleep(1)
    return None


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def complement(iv, lo, hi):
    gaps, cur = [], lo
    for s, e in iv:
        if e < lo or s > hi:
            continue
        if s > cur:
            gaps.append([cur, min(s - 1, hi)])
        cur = max(cur, e + 1)
    if cur <= hi:
        gaps.append([cur, hi])
    return [g for g in gaps if g[1] >= g[0]]


def overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def span_len(iv):
    return sum(e - s + 1 for s, e in merge(iv))


def min_set(spans, target, L):
    """Greedy interval cover of [1, L] down to the target fraction."""
    spans = [(s, e, p) for s, e, p in spans if e >= s]
    chosen, chosen_spans, chosen_ids = [], [], set()
    goal = target * L
    while True:
        cur = span_len(chosen_spans)
        best, best_gain, best_len = None, 0, cur
        for s, e, p in spans:
            if p in chosen_ids:
                continue
            gain = span_len(chosen_spans + [(s, e)]) - cur
            if gain > best_gain:
                best, best_gain, best_len = (s, e, p), gain, cur + gain
        if best is None:
            break
        chosen.append(best[2])
        chosen_ids.add(best[2])
        chosen_spans.append((best[0], best[1]))
        if best_len >= goal:
            break
    return len(chosen), round(100 * span_len(chosen_spans) / L, 1), chosen


def main():
    proteins, seen = [], set()
    for acc, cat in CURATED:
        if acc in seen:
            continue
        seen.add(acc)
        print(f"[{len(proteins)+1}] {acc}", flush=True)
        u = get(UNIPROT.format(acc), "uniprot")
        if not u:
            print("  skip", flush=True)
            continue
        desc = u.get("proteinDescription", {})
        name = (desc.get("recommendedName") or {}).get("fullName", {}).get("value") \
            or (desc.get("submissionNames") or [{}])[0].get("fullName", {}).get("value") or acc
        genes = [g.get("geneName", {}).get("value") for g in u.get("genes", [])]
        genes = [g for g in genes if g]
        L = u.get("sequence", {}).get("length", 0)

        raw = get(BEST.format(acc), "pdb") or {}
        rows = raw.get(acc) or []
        by_pdb = {}
        for r in rows:
            pid = (r.get("pdb_id") or "").lower()
            if not pid:
                continue
            prev = by_pdb.get(pid)
            if prev is None or (r.get("coverage") or 0) > (prev.get("coverage") or 0):
                by_pdb[pid] = r
        rows = list(by_pdb.values())
        # keep the longest constructs if a protein has a huge number of entries
        rows.sort(key=lambda r: (r.get("unp_end") or 0) - (r.get("unp_start") or 0), reverse=True)
        truncated = len(rows) > 400
        rows = rows[:400]

        spans = []
        for r in rows:
            try:
                spans.append((int(r["unp_start"]), int(r["unp_end"]), r["pdb_id"].lower(), r))
            except (KeyError, TypeError, ValueError):
                continue
        union = merge([(s, e) for s, e, _, _ in spans])
        covered = sum(e - s + 1 for s, e in union)

        best = None
        for s, e, pid, r in spans:
            res = r.get("resolution") or 99
            key = (e - s + 1, -(res if res else 99))
            if best is None or key > best[0]:
                best = (key, s, e, pid, r)

        out_best, resolved, gaps = None, [], []
        if best:
            _, s, e, pid, r = best
            mapping = get(MAP.format(pid), "map") or {}
            uni = (mapping.get(pid) or {}).get("UniProt") or {}
            offs = {}
            for m in (uni.get(acc) or {}).get("mappings", []):
                try:
                    offs[m["struct_asym_id"]] = m["unp_start"] - m["start"]["residue_number"]
                except (KeyError, TypeError):
                    continue
            cov = get(COVER.format(pid), "cover") or {}
            obs = []
            for mol in (cov.get(pid) or {}).get("molecules") or []:
                for ch in mol.get("chains", []):
                    shift = offs.get(ch.get("struct_asym_id"))
                    if shift is None:
                        continue
                    for o in ch.get("observed", []):
                        a = o["start"].get("residue_number")
                        b = o["end"].get("residue_number")
                        if a is None or b is None:
                            continue
                        obs.append((a + shift, b + shift))
            if obs:
                obs = [(max(a, s), min(b, e)) for a, b in obs]
                resolved = merge([o for o in obs if o[1] >= o[0]])
            else:
                resolved = [[s, e]]
            gaps = complement(resolved, s, e)

        # gaps of the whole protein: before / after the construct, plus internal holes
        all_gaps = []
        for g in complement([[s, e]], 1, L):
            if g[0] < (best[1] if best else 1):
                all_gaps.append({"s": g[0], "e": min(g[1], (best[1] - 1) if best else 0), "kind": "outside"})
        if best:
            for g in gaps:
                all_gaps.append({"s": g[0], "e": g[1], "kind": "inside"})
            tail = complement([[s, e]], 1, L)
            for g in tail:
                if g[0] > e:
                    all_gaps.append({"s": g[0], "e": min(g[1], L), "kind": "outside"})
        all_gaps = [g for g in all_gaps if g["e"] >= g["s"]]
        for g in all_gaps:
            g["len"] = g["e"] - g["s"] + 1
            g["pos"] = "N端" if g["e"] < (best[1] if best else L) else (
                "C端" if g["s"] > (best[2] if best else 1) else "内部")
            best_alt, best_cov = None, 0
            for s2, e2, pid2, _ in spans:
                if best and pid2 == best[3]:
                    continue
                c = overlap((g["s"], g["e"]), (s2, e2)) / g["len"]
                if c > best_cov:
                    best_alt, best_cov = pid2.upper(), c
            g["alt"] = {"pdb": best_alt, "cover": round(best_cov * 100)} if best_cov >= 0.5 else None

        k, pct, chosen = min_set([(s, e, pid) for s, e, pid, _ in spans], 0.95, L) if spans else (0, 0, [])

        af = None
        a = get(AF.format(acc), "af")
        if a:
            a = a[0]
            af = {
                "plddt": round(a.get("globalMetricValue") or 0, 1),
                "very_low": round((a.get("fractionPlddtVeryLow") or 0) * 100, 1),
                "low": round((a.get("fractionPlddtLow") or 0) * 100, 1),
                "confident": round((a.get("fractionPlddtConfident") or 0) * 100, 1),
                "very_high": round((a.get("fractionPlddtVeryHigh") or 0) * 100, 1),
            }

        longest = max(all_gaps, key=lambda g: g["len"]) if all_gaps else None
        inside_gap = sum(g["len"] for g in all_gaps if g["kind"] == "inside")
        best_span_pct = round(100 * (best[2] - best[1] + 1) / L, 1) if best else 0
        best_model_pct = round(best_span_pct * ((best[4].get("coverage") or 0)), 1) if best else 0
        union_pct = round(100 * covered / L, 1)
        inside_pct = round(100 * inside_gap / L, 1)

        if not best:
            verdict = "none"
        elif best_model_pct >= 90 and inside_pct <= 5:
            verdict = "complete"
        elif union_pct < 45 or best_model_pct < 25:
            verdict = "fragment"
        else:
            verdict = "partial"

        proteins.append({
            "acc": u.get("primaryAccession", acc),
            "gene": genes[0] if genes else "",
            "name": name,
            "organism": u.get("organism", {}).get("scientificName", ""),
            "length": L,
            "category": cat,
            "pdb_count": len(by_pdb),
            "truncated": truncated,
            "union": union,
            "union_pct": union_pct,
            "best": {
                "pdb": best[3].upper(), "start": best[1], "end": best[2],
                "span": best[2] - best[1] + 1, "span_pct": best_span_pct,
                "model_pct": best_model_pct,
                "method": best[4].get("experimental_method", ""),
                "resolution": best[4].get("resolution"),
                "completeness": round((best[4].get("coverage") or 0) * 100, 1),
            } if best else None,
            "resolved": resolved,
            "gaps": sorted(all_gaps, key=lambda g: -g["len"]),
            "inside_gap_pct": inside_pct,
            "minset": {"k": k, "cover": pct, "pdbs": [c.upper() for c in chosen]},
            "af": af,
            "verdict": verdict,
        })
        print(f"  -> {name[:40]:40s} L={L} pdb={len(by_pdb)} union={union_pct}% "
              f"best={best_span_pct}% gaps={len(all_gaps)} k={k} {verdict}", flush=True)
        time.sleep(0.05)

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump({"generated": time.strftime("%Y-%m-%d"), "proteins": proteins},
                  f, ensure_ascii=False, separators=(",", ":"))
    print(f"wrote {OUT}: {len(proteins)} proteins, {os.path.getsize(OUT)//1024} KB", flush=True)


if __name__ == "__main__":
    main()
