"""Decode paid closing trials and bound what fewer named catchers can distinguish."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = runpy.run_path(str(HERE.parent / "read.py"))
BLOCKS = ("024135", "153042", "450321")
HEARD = (0, 2, 4)


def match(books, data):
    """Read only named catcher and marker books at their actual closing transactions."""
    previous = [0, 0, 0]
    changes = []
    for n, trial in enumerate(books):
        counts = []
        for station, donor, i, pair in zip(
            (data["rim"][i] for i in HEARD), data["marks"], HEARD, trial, strict=True
        ):
            out, ins = data["sites"][str(station)]
            giver = data["ring"][i]
            c, d = map(bytes.fromhex, pair)
            pay, take = data["sites"][str(donor)]
            close = 3 + ins.index(donor)
            assert c.count(close) == 1 and c[-1] == close
            assert d.count(pay.index(station)) == 1
            before = d[:d.index(pay.index(station))]
            assert before in (b"", bytes([3 + take.index(station)]))
            assert len(before) == c[:-1].count(out.index(donor))
            assert all(w < 3 or w == 3 + ins.index(giver) for w in c[:-1])
            counts.append(c[:-1].count(3 + ins.index(giver)))
        if n:
            delta = [v - u for u, v in zip(previous, counts, strict=True)]
            assert set(delta) <= {0, 1} and sum(delta) <= 1
            changes.append(delta)
        else:
            assert counts == [0, 0, 0]
        previous = counts
    assert len(books) == 19 and previous == [3, 3, 3]
    word = []
    for s in range(0, 18, 6):
        for column in zip(*changes[s:s + 6], strict=True):
            assert sum(column) == 1
            word.append(column.index(1) + 1)
    return tuple(word)


def all_orders(rooted, step, exit_at, phase):
    # Each full permutation restores the setting, so even arbitrary future
    # choices cannot separate two settings with identical answers to all 720.
    words = {h: [bytearray() for _ in range(6)] for h in rooted}
    for order in permutations(range(6)):
        for h in rooted:
            now = h
            hits = [0] * 6
            for pos, u in enumerate(order, 1):
                j = exit_at[now, u]
                assert hits[j] == 0
                hits[j] = pos
                now = step[now, u]
            assert now == h and all(hits)
            for j, t in enumerate(hits):
                words[h][j].append(t)
    expected = {0: (224, 411), 1: (260, 136), 2: (290, 44), 3: (300, 23)}
    for n in (1, 2):
        for readers in combinations(range(6), n):
            groups = defaultdict(Counter)
            for h in rooted:
                key = tuple(bytes(words[h][j]) for j in readers)
                groups[key][phase[h]] += 1
            correct = sum(max(freq.values()) for freq in groups.values())
            clashes = sum(sum(a*b for a, b in combinations(freq.values(), 2)) for freq in groups.values())
            ds = readers[-1] - readers[0]
            assert (correct, clashes) == expected[min(ds, 6 - ds)]
    print("All 720 restoring orders: single and two-catcher best uniform scores 224, 260, 290, 300 of 320 (one, adjacent, distance two, opposite).")


def main():
    data = SOURCE["load"](HERE / "books.json.gz")
    reference = SOURCE["load"](SOURCE["PARTICLES"] / "charge/buried_target/books.json.gz")
    ring, rim = data["ring"], data["rim"]
    assert (ring, rim) == (reference["ring"], reference["rim"])
    physical = SOURCE["PHYSICAL"]
    for name, (out, ins) in data["sites"].items():
        assert out == [physical["door"](202, int(name), k)[0] for k in range(3)]
        assert ins == sorted((v for v in out if not physical["drains"](202, v)), reverse=True)
    exterior = [v for u in rim for v in data["sites"][str(u)][0] if v not in ring]
    assert len(set(exterior)) == len(exterior) == 12
    assert all(not physical["drains"](202, u) for u in exterior)
    doors, rooted, step, exit_at = SOURCE["calibration"](reference)
    bias = SOURCE["offsets"](doors)
    phase = {h: SOURCE["chamber_phase"](h, bias) for h in rooted}
    found = {}
    bare_words = set()
    assert len(data["cases"]) == len(rooted) == 320
    for h in rooted:
        trials, bare = data["cases"]["".join(map(str, h))]
        reading = match(trials, data)
        assert reading not in found
        found[reading] = phase[h]
        predicted = []
        for block in BLOCKS:
            now = h
            exits = []
            for u in map(int, block):
                exits.append(exit_at[now, u])
                now = step[now, u]
            assert now == h and sorted(exits) == list(range(6))
            predicted += [exits.index(j) + 1 for j in HEARD]
        assert tuple(predicted) == reading
        for i, v in enumerate(rim):
            out, ins = data["sites"][str(v)]
            c = bytes.fromhex(bare[6 + i])
            assert len(c) == 5 and c.count(3 + ins.index(ring[i])) == 3
            assert c.count(out.index(ring[i])) == 0
            assert all(c.count(out.index(e)) == 1 for e in out if e != ring[i])
            donor = bytes.fromhex(bare[i])
            assert donor.count(data["sites"][str(ring[i])][0].index(v)) == 3
        assert all(trials[-1][j][0][:-2] == bare[6+i] for j, i in enumerate(HEARD))
        bare_words.add(tuple(bare[6 + i] for i in HEARD))
    assert bare_words == {("0505000501",) * 3}
    assert Counter(found.values()) == {k: 64 for k in range(5)}
    print("6,080 paid three-catcher trials: 320 distinct nine-position readings, 64 in each signed class. One identical bare three-catcher book.")
    all_orders(rooted, step, exit_at, phase)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
