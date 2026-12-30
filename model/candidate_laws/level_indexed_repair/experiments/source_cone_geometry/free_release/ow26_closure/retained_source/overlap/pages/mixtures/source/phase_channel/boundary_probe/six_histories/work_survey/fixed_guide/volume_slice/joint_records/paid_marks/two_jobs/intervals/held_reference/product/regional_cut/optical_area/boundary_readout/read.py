"""Read exterior flash response and the separately purchased boundary triangle."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "read.py"))
REG = OPT["R"]
load = OPT["load"]


def prefix(book, home, n):
    word = bytes.fromhex(book.get(str(home), ""))
    endings = [j + 1 for j, byte in enumerate(word) if byte % 8 >= 3]
    return None if len(endings) < n else word[: endings[n - 1]]


def survey():
    region = load(HERE.parents[1] / "books.json.gz")
    geo = REG["G"]
    ref = load(geo["HERE"] / "books.json.gz")["5"]
    vs = ref["landmarks"]
    for case in region.values():
        survey = case["survey"]
        compare = geo["SURVEY"]["compare_books"]

        def counts(book):
            return compare(book, survey["local"], ref["roster"], vs)

        idle = counts(survey["empty"])
        cols = {}
        for h in vs:
            budget = counts(survey["columns"]["96"][str(h)])
            cols[h] = {j: budget[j] - idle[j] for j in vs}
        edges = [
            cols[u][u] + cols[v][v] - cols[v][u] - cols[u][v]
            for u, v in combinations(vs, 2)
        ]
        assert edges == [197, 190, 198, 288, 310, 286]
    sides = [F(k, 288) for k in edges[3:]]
    a, b, c = sides
    triangle = (2 * (a * b + b * c + c * a) - (a * a + b * b + c * c)) / 16
    total, volume = geo["geometry"](tuple(edges), 96)[:2]
    print(
        "Common measured total work area and volume",
        total,
        volume,
        "outer triangle squared area",
        triangle,
    )
    return vs, sqrt(triangle)


def main():
    vs, area = survey()
    reference = load(HERE.parent / "held.json.gz")
    chart = reference["roster"]
    product = load(HERE.parents[2] / "books.json.gz")
    panel = load(REG["H"]["JOBS"] / "jobs.json.gz")["5"]
    bits = {
        name: REG["H"]["read_specimen"](name, specimen["report"], panel)[0]
        for name, specimen in product["specimens"].items()
    }
    for held in (False, True):
        arms = {}
        files = ("held", "pair-held") if held else ("books", "pair-books")
        for paired, file in enumerate(files):
            report = load(HERE / (file + ".json.gz"))
            assert vs == report["vertices"] and set(bits) == set(report["samples"])
            assert report["dose"] == 1 + held
            exterior = report["exterior"]
            assert len(exterior) == 6
            assert set(exterior) == {
                h
                for v in vs
                for h in chart[str(v)]["doors"]
                if h is not None and str(h) in chart
            } - set(vs)
            park = str(report["park"])
            gates = Counter()
            light_words, dark_words = set(), set()
            middle_on, middle_off = set(), set()
            words_by_source = {}
            for name, case in report["samples"].items():
                a, b = bits[name]
                samples = case["shots"]
                assert samples["None"] == reference["samples"][name]["zero"]
                assert set(samples) == (
                    {"both", park, "None"}
                    if paired
                    else {park, "None", *map(str, exterior)}
                )
                for label, book in samples.items():
                    OPT["edges"](book, chart)
                    for n in (4, 8, 12):
                        base = tuple(prefix(samples["None"], h, n) for h in vs)
                        test = tuple(prefix(book, h, n) for h in vs)
                        assert None not in base and None not in test
                        on = tuple(x != y for x, y in zip(base, test, strict=True))
                        if label in (park, "None"):
                            assert not any(on)
                        else:
                            gates[n] += sum(on)
                        if n != 12:
                            continue
                        if label.endswith("364098"):
                            assert on == (False, b == 0, True, False)
                        if label.endswith("364100"):
                            assert on == (False, False, True, (held or a == 0))
                        if label == "both":
                            assert on == (False, b == 0, True, (held or a == 0))
                            arms[name] = int(all(on[1:]))
                            if name.endswith("EE"):
                                middle_off.add(base[2])
                                middle_on.add(test[2])
                                light_words.add(test[1:])
                                dark_words.add(base[1:])
                                words_by_source[name] = test[1:]
            print(
                file,
                "sensitive vertex/exposure comparisons (all writer preparations)",
                gates,
            )
            if paired:
                assert len(words_by_source) == len(light_words) == len(dark_words) == 4
                assert light_words.isdisjoint(dark_words) and middle_on.isdisjoint(
                    middle_off
                )
        fractions = []
        for arm in ("direct", "crossed", "product"):
            chosen = [
                name
                for window in product["paths"].values()
                for name in window[arm]
                if name.endswith(" EE")
            ]
            f = F(sum(arms[name] for name in chosen), len(chosen))
            fractions.append(f)
            print(files[1], arm, "triangle fraction", f, "area", f * area)
        assert fractions == ([F(1, 2)] * 3 if held else [F(7, 16), F(1, 16), F(1, 4)])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
