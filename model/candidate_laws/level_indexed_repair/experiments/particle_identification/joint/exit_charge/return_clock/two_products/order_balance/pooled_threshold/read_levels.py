"""Reconstruct both survey endpoints from paid contacts on the two physical charts."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
POOL = runpy.run_path(str(HERE / "read.py"))
load, decode, paid = POOL["load"], POOL["decode"], POOL["assert_paid"]


def read(d, original):
    ring, rim, paths, roster = (d[k] for k in ("ring", "rim", "paths", "roster"))
    turns = {}
    for key, path in paths.items():
        i = int(key)
        assert path[0] == rim[i]
        word = [ring[i], *path]
        turns[key] = tuple(
            (roster[str(v)][0].index(w) - roster[str(v)][0].index(u)) % 3
            for u, v, w in zip(word, word[1:], word[2:])
        )
    terminals = {path[-1] for path in paths.values()} | {rim[4]}
    for name, row in d["cases"].items():
        expected = {"science": [ring[3]] * 2, "dark": [], "placed": rim[2:4]}
        assert row["grants"] == expected[name]
        assert row["science"] == (original if name == "science" else {})
        assert decode(row["science"], roster)[0] == (
            Counter({(ring[3], rim[3]): 1, (ring[3], ring[2]): 1, (ring[2], rim[2]): 1})
            if name == "science"
            else Counter()
        )
        assert set(row["gates"]) == {"", "2", "3", "23", "32"}
        for key, trial in row["gates"].items():
            counts = Counter()
            for i, leg in zip(key, trial["legs"], strict=True):
                path = paths[i]
                for (u, v), report in zip(zip(path, path[1:]), leg, strict=True):
                    if name == "dark":
                        assert report == [8, {}]
                    else:
                        paid(report, roster, u, v)
                if name != "dark":
                    counts[path[-1]] += 1
            assert set(map(int, trial["prices"])) == terminals
            for u in terminals:
                receipts = trial["prices"][str(u)]
                assert receipts[:-1] == [[8, {}]] * (2 - counts[u])
                code, words = receipts[-1]
                b = bytes.fromhex(words[str(u)])
                assert code == 0 and len(b) == 1 and b[0] < 3
                paid(receipts[-1], roster, u, roster[str(u)][0][b[0]])
    return turns


def main():
    archive = load(HERE / "levels.json.gz")
    original = load(HERE.parent / "continuation.json.gz")
    turns = {}
    for level, row in archive.items():
        old = original[level]
        assert row["ring"] + row["rim"] == old["sites"][:12]
        expected_words = old["records"]["34"]["science"][0]
        turns[level] = read(row, expected_words)
    assert turns["1"] == turns["202"]
    small, big = (archive[k]["paths"] for k in ("1", "202"))
    assert [small[i][-1] for i in "23"] == [11, 93] and 11 == archive["1"]["rim"][4]
    assert [big[i][-1] for i in "23"] == [33360908, 33360908] and 33360908 != archive[
        "202"
    ]["rim"][4]
    assert [len(turns["1"][i]) for i in "23"] == [8, 5]
    # Minimax relative distortion of the two stopping works about a common scale.
    k = (Fraction("1776.93") - Fraction("105.6583755")) / (
        Fraction("105.6583755") - Fraction("0.51099895069")
    )
    nominal = Fraction(3, 2)
    delta = (k - nominal) / (k + nominal)
    assert nominal * (1 + delta) / (1 - delta) == k and Fraction(
        ".8275"
    ) < delta < Fraction(".8276")
    print(
        "The same two queries (8 and 5 paid turns) meet at 33360908 on 202 and reach 11 and 93 on 1."
    )
    print(
        "First local tasks need 0 extra grants at the joint terminal versus 1 at each separate terminal."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
