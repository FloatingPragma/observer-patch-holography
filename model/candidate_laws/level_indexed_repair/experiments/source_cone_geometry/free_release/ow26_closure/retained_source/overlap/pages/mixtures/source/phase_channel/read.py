"""Replay dated pages, matched tickets, paid channel controls and finite information."""

from collections import Counter
from copy import deepcopy
from itertools import product
from math import isclose, log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
load = SOURCE["load"]
Reader = SOURCE["REPLAY"]["Reader"]
WORDS = tuple(product(range(2), repeat=2))


def receipts(raw):
    return tuple(word % 8 - 3 for word in bytes.fromhex(raw) if word % 8 >= 3)


def donor_bits(words, hubs):
    bits = []
    for h in hubs:
        changes = [
            1 if word % 8 < 3 else -1 for word in bytes.fromhex(words.get(str(h), ""))
        ]
        net = sum(changes)
        assert net in (0, 3)
        bits.append(net // 3)
    return tuple(bits)


def date_decoder(trials, z):
    pilots = {
        tuple(map(int, k[-2:])): receipts(v["words"][str(z)])
        for k, v in trials.items()
        if k.startswith("pilot")
    }
    assert len(pilots) == 9
    codes = {}
    for digits, tape in pilots.items():
        for n in range(1, len(tape) + 1):
            prefix = tape[:n]
            if all(
                other == digits or word[:n] != prefix for other, word in pilots.items()
            ):
                # A silent or shorter other pilot cannot itself be decoded by waiting.
                codes[prefix] = digits
                break
    assert len(codes) == 9
    assert all(a == b or b[: len(a)] != a for a in codes for b in codes)
    return codes


def decode(ports, codes):
    (result,) = (
        digits for prefix, digits in codes.items() if ports[: len(prefix)] == prefix
    )
    return result


def check_collar(width, src, panel, prep, binary, dates):
    w = prep["w"]
    (z,) = (int(h) for h in binary["roster"] if h.endswith("364096"))
    roster = prep["roster"] | binary["roster"] | dates["roster"]
    marks = panel["settings"]["both"]["marks"]
    date_codes = date_decoder(dates["tests"]["00/00"], z)
    binary_codes = {
        (0, 0, 2): (0, 0),
        (0, 0, 1): (0, 1),
        (0, 2): (1, 0),
        (0, 1): (1, 1),
    }
    assert max(map(len, date_codes)) == (4 if width == "3" else 5)
    w_readings, z_before = set(), set()
    parity_words = {}
    for key, shot in prep["shots"].items():
        s, m = key.split("/")
        reader = Reader(marks, roster)
        opening = src["cases"][s]["pre"]
        source = donor_bits(opening, src["hubs"])
        assert source == tuple(map(int, s))
        reader.follow(opening)
        for frame in shot["frames"]:
            reader.follow(frame)
        assert reader.credit[w] == shot["finalCredit"] == 1
        pages = reader.snapshot(w)[1]
        assert pages == [shot["finalPages"][i] for i in (0, 7)]
        if m == "single":
            assert tuple(v[1] - 1 for v in pages) == source
            continue
        msg = donor_bits(shot["frames"][0], src["hubs"])
        assert msg == tuple(map(int, m))
        sums = tuple(a + b for a, b in zip(source, msg, strict=True))
        phase = tuple(i % 2 for i in sums)
        w_word = "".join(f.get(str(w), "") for f in (opening, *shot["frames"]))
        w_readings.add(
            (w_word, tuple(tuple(v) if v else None for v in shot["finalPages"]))
        )
        z_before.add(
            (
                "".join(f.get(str(z), "") for f in (opening, *shot["frames"])),
                tuple(tuple(v) for v in reader.snapshot(z)[1]),
            )
        )
        for reports, codes in ((binary, binary_codes), (dates, date_codes)):
            for program, data in reports["tests"][key].items():
                n = len(data["meters"]) // 2
                assert n == (2 if reports is binary else 3)
                pilots = program.startswith("pilot")
                if pilots:
                    expected = tuple(map(int, program[-2:]))
                elif reports is dates:
                    expected = sums
                else:
                    expected = (phase[0] ^ (program == "reversed"), phase[1])
                chosen = []
                for i, (home, author, stamp) in enumerate(data["meters"]):
                    side, role = divmod(i, n)
                    assert reader.snapshot(home)[1][side] == [author, stamp]
                    assert author == panel["writers"][side] and stamp == 2 + sums[side]
                    if role == expected[side]:
                        chosen.append(home)
                assert chosen == data["funded"]
                end = deepcopy(reader)
                end.follow(data["words"])
                assert [reader.credit[z], end.credit[z]] == data["clock"]
                assert reader.credit[z] == 9
                ports = receipts(data["words"][str(z)])
                assert decode(ports, codes) == expected
                if reports is binary and program == "ordinary":
                    word = data["words"][str(z)]
                    assert parity_words.setdefault(expected, word) == word
    assert len(w_readings) == len(z_before) == 1 and len(parity_words) == 4
    print(
        f"Collar {width}: Z can read the two phases by receipt 12; "
        f"the two dates by receipt {9 + max(map(len, date_codes))} on each applicable prefix."
    )


def entropy(counts):
    total = sum(counts.values())
    return -sum(n / total * log2(n / total) for n in counts.values())


def information(counts, encoder):
    joint, output = Counter(), Counter()
    for s, n in counts.items():
        for x in WORDS:
            y = encoder(s, x)
            joint[x, y] += n
            output[y] += n
    return 2 + entropy(output) - entropy(joint)


def main():
    src, _, panels, _ = SOURCE["source_books"]()
    cohort = load(HERE.parent / "books.json.gz")
    prep, binary, dates = [
        load(HERE / name)
        for name in ("books.json.gz", "reports.json.gz", "dates.json.gz")
    ]
    for width, panel in panels.items():
        check_collar(width, src, panel, prep[width], binary[width], dates[width])
        measured = {}
        for name, recorded in cohort[width]["outputs"].items():
            counts = Counter(
                tuple(stamp - 1 for author, stamp in report) for report in recorded
            )
            assert set(counts) == set(WORDS)
            measured[name] = counts
            h = entropy(counts)
            marginal = [Counter() for _ in range(2)]
            for s, n in counts.items():
                for i, bit in enumerate(s):
                    marginal[i][bit] += n
            parity = information(
                counts, lambda s, x: tuple(a ^ b for a, b in zip(s, x))
            )
            full = information(counts, lambda s, x: tuple(a + b for a, b in zip(s, x)))
            assert isclose(parity + h, 2, abs_tol=1e-12)
            assert isclose(
                full, parity + (h + sum(map(entropy, marginal))) / 4, abs_tol=1e-12
            )
            print(
                f"{width} {name}: source {h:.6f}, phases {parity:.6f}, dates {full:.6f} bits"
            )
        if width == "3":
            early, late = measured["early next"], measured["ordinary next"]
            assert [early[s] for s in WORDS] == [7, 4, 4, 4]
            assert [late[s] for s in WORDS] == [2, 3, 6, 8]
            slope = -sum((late[s] - early[s]) / 19 * log2(early[s] / 19) for s in WORDS)
            assert isclose(slope, 5 / 19 * log2(7 / 4))
            assert entropy(late) < entropy(early) and slope > 0
            print(
                f"At the early narrow reference the required area slope is {-slope:.6f} bits per unit mixture."
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    main()
