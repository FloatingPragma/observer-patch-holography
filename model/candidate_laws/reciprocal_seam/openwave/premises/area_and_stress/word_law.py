"""Law of the boundary-word count of fixed two-cell cuts of the complete Level 1 sphere.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/area_and_stress/word_law.py

Over the ordinary preparation (home loads independent with odds 1, 5, 1) with the Book of the registered seed held
fixed, the cut's carrier sides, enrolled rim seams, rim matching and every journal version are the same for every
home-load word, because enrollment and ballots are drawn independently of the loads. The number of strict births
whose seam crosses the rim is not. Cuts: the two-cell cuts that carry four boundary words in the registered history
and the cut of each registered birth pair. Uses the archive reader and replay of archive_area.py.
Writes word-law.json beside this file.
"""
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import json
import sys

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("archive_area", HERE / "archive_area.py")
area = importlib.util.module_from_spec(spec)
spec.loader.exec_module(area)


def word_law(rim, local, memo):
    """Distribution of the number of strict births on the rim seams, by the replay of archive_area."""
    relevant = set()
    for g in rim:
        relevant |= area.closed_set(g, local, memo)
    order = sorted(relevant, key=lambda h: h[2])
    last = {}
    for i, h in enumerate(order):
        last[h[0]] = last[h[1]] = i
    rim = set(rim)
    states, seen = {((), 0): 1}, set()
    for i, h in enumerate(order):
        for x in h[:2]:
            if x not in seen:
                seen.add(x)
                grown = {}
                for (key, k), w in states.items():
                    for v in range(3):
                        kk = (tuple(sorted(key + ((x, v),))), k)
                        grown[kk] = grown.get(kk, 0) + w * area.ODDS[v]
                states = grown
        moved = {}
        for (key, k), w in states.items():
            d = dict(key)
            if {d[h[0]], d[h[1]]} == {0, 2}:
                d[h[0]] = d[h[1]] = 1
                k += h in rim
            for x in h[:2]:
                if last[x] == i:
                    del d[x]
            kk = (tuple(sorted(d.items())), k)
            moved[kk] = moved.get(kk, 0) + w
        states = moved
    total = 7 ** len(seen)
    law = {}
    for (key, k), w in states.items():
        law[k] = law.get(k, 0) + F(w, total)
    area.require(sum(law.values()) == 1, "the word law does not sum to one")
    return law


def main():
    nb, rev, rows, receipts, run = area.load(1)
    seams, local = area.seams_of(nb, rev, rows)
    seam_of = {(g[0], g[1]): g for g in seams}
    memo = {}
    cuts = []
    for a in range(len(rows)):
        for s in range(3):
            b = int(nb[a, s])
            if a >= b:
                continue
            rim = [seam_of[(min(x, y), max(x, y))] for x in (a, b) for y in map(int, nb[x])
                   if y not in (a, b) and (min(x, y), max(x, y)) in seam_of]
            cuts.append(((a, b), rim, int(sum(g[3] for g in rim))))
    births = [g[:2] for g in seams if g[3]]
    chosen = [c for c in cuts if c[2] == 2] + [c for c in cuts if c[0] in births]
    out = {"release": area.RELEASE, "seed": area.SEED, "generated_by": "word_law.py",
           "preparation": "home loads independent with odds 1, 5, 1; Book of the seed held fixed",
           "inputs": {"run_manifest_sha256": area.file_sha(area.RUNS / "manifest.json"),
                      "level1_archive_sha256": run["archive_sha256"],
                      "level1_primary_rows_sha256": run["primary_rows_sha256"]},
           "level_1_cuts": []}
    for (a, b), rim, real in chosen:
        law = word_law(rim, local, memo)
        mean = sum(k * p for k, p in law.items())
        area.require(mean == sum(area.birth_probability(g, local, memo) for g in rim), "mean differs from the seam sum")
        out["level_1_cuts"].append({
            "owners_inside": [int(a), int(b)], "carrier_sides": 4, "enrolled_rim_seams": len(rim),
            "words_in_the_registered_history": 2 ** real,
            "probability_of_1_2_4_words": [str(law.get(k, F(0))) for k in (0, 1, 2)],
            "decimal": [round(float(law.get(k, F(0))), 6) for k in (0, 1, 2)], "mean_bits": str(mean)})
    (HERE / "word-law.json").write_text(area.compact(json.dumps(out, indent=1)) + "\n")
    for r in out["level_1_cuts"]:
        print(r["owners_inside"], "enrolled rim", r["enrolled_rim_seams"], "registered words",
              r["words_in_the_registered_history"], "P(1, 2, 4 words) =", r["probability_of_1_2_4_words"], r["decimal"])


if __name__ == "__main__":
    sys.exit(main())
