"""Identify the source without sharing the first analyzer setting."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LIMIT = run_path(str(HERE / "dimension.py"))
OPT = LIMIT["READER"]
X = OPT["X"]


def sign(onward, side):
    if onward.bit_count() == 1:
        return onward <= side
    assert onward.bit_count() == 3
    return (15 ^ onward) in (1, 4)


def identify(marks, pages, bit):
    """Use only the delivered marks, retained pair and one earlier answer."""
    if marks.bit_count() == 1:
        return marks
    (pair, (author, _)), = pages.items()
    pair = int(pair)
    if marks.bit_count() == 3 and author != 32677859:
        return marks
    candidates = pair if marks != 15 else 15 ^ pair
    assert candidates.bit_count() == 2
    low = candidates & -candidates
    choice = low if bit else (candidates ^ low)
    return choice if marks != 15 else 15 ^ choice


def check():
    optical = OPT["load"](HERE / "books.json.gz")
    retained = OPT["load"](HERE / "pages.json.gz")
    checks = Counter()
    for sense in (-1, 1):
        outcomes = defaultdict(set)
        twins = []
        path = OPT["path_and_doors"](sense)
        for source in LIMIT["SOURCES"]:
            name = f"{sense}/{source}"
            row = optical[name]
            first, second = [g[0][-1] for g in row["gates"][:2]]
            inlet = row["gates"][0][0][-2]
            before = path[path.index(first)-1]
            assert (first, second) == (32673410, 32677812)
            for pair in LIMIT["SETTINGS"]:
                key = f"{pair}/0"
                books = row["rows"][key]["books"]
                payments = OPT["scatter"](row["chart"], books)
                letters = {}
                for word in bytes.fromhex(books[str(first)]):
                    marks, slot = divmod(word, 8)
                    if slot >= 3:
                        sender = row["chart"][str(first)][1][slot-3]
                        assert payments[sender, first] == [marks]
                        letters[sender] = marks
                assert set(letters) == {before, inlet}
                bit = sign(letters[before], letters[inlet])
                raw = books[str(X)]
                word, = bytes.fromhex(raw)
                assert word % 8 >= 3
                pages = retained[name]["pages"][key][str(X)]
                answer = identify(word >> 3, pages, bit)
                assert answer == source
                observation = raw, tuple(sorted((k, *v) for k, v in pages.items()))
                outcomes[observation].add(source)
                checks[sense] += 1
                if (source, pair) in ((1, 12), (4, 9)):
                    twins.append((books[str(second)], observation, bit))
        assert Counter(map(len, outcomes.values())) == {1: 12, 2: 12}
        assert twins[0][:2] == twins[1][:2] and twins[0][2] != twins[1][2]
        # With no apparatus reading, the four singletons form a clique:
        # each pair collides at X for at least one choice of setting.
        assert {frozenset(s) for s in outcomes.values() if len(s) == 2 and max(s) <= 8
                and all(v.bit_count() == 1 for v in s)} == {
            frozenset((i, j)) for i in (1, 2, 4, 8) for j in (1, 2, 4, 8) if i < j
        }
        code = {s: ((s if s.bit_count() == 1 else s ^ 15).bit_length() - 1)
                for s in LIMIT["SOURCES"]}
        assert all(len({code[s] for s in values}) == len(values) for values in outcomes.values())
    assert checks == {-1: 56, 1: 56}
    return sum(checks.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), "source and first-setting cases with the setting withheld")
