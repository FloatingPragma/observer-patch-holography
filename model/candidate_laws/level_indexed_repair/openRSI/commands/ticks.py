"""Local signed-entry counts and receiver timing in the seven-buyer experiment."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "marks.py"))
NAMES = "UCBHVDW"


def offsets(books):
    u, c, b, h, v, d, w = (books[t] for t in NAMES)
    return (
        -int(u[1] == "c"),
        -2 * int(c[0] == "U"),
        -1 - int(b[0] == "c"),
        -4 + 2 * int(h[0] == "V"),
        {"e": -2, "h": -1, "d": 1}[v[0]],
        2 * int(d[2] == "v"),
        -int(w[0] == "d"),
    )


def readings(shifts, k, x=0, y=1):
    extra = x, 2 * x, 1 - y, 2 * (1 - y), 1 - y, 0, x
    return [6 * k + t + e for t, e in zip(shifts, extra, strict=True)]


def contacts(words, k, raw, priority, at):
    """Predict the same seven endpoints by identifying contacts instead."""
    u, c, b, h, v, d, w = (words[t] for t in NAMES)
    nth = C["mark"]
    s = 3 + priority.index(at[1941])
    return [
        nth(bytes.fromhex(raw), s, k),
        nth(c, "w", k),
        max(nth(b, "e", k), nth(b, "C", k)),
        nth(h, "e", k),
        max(nth(v, "E", k), nth(v, "D", k + int(v.startswith("d")))),
        d.index("v", nth(d, "e", k)) + 1,
        max(nth(w, "C", k), nth(w, "D", k)),
    ]


def lengths(orders, mix, charts):
    counts = Counter()
    for archive, controls in ((orders, True), (mix, False)):
        for key, panel in archive.items():
            chart, labels, at = charts[key]
            for i, (_, runs) in (panel[1] if controls else panel).items():
                for word, (stops, books, _) in runs.items():
                    words = C["decode"](chart, labels, books)
                    q = offsets(words)
                    bits = C["BASE"]["OPENING"][int(i)]
                    assert stops[3][:7] == readings(q, 1, *bits)
                    counts["first"] += 1
                    for k, op in enumerate(word, 2):
                        before, after = stops[5 * k - 3 : 5 * k - 1]
                        bits = C["OLD"]["image"](bits, op)
                        assert after[:7] == readings(q, k, *bits)
                        counts["after"] += 1
                        if op in "JKG":
                            assert before[:7] == readings(q, k)
                            assert before[:7] == contacts(
                                words, k, books[0], chart[labels[0]][1], at
                            )
                            for r, a in zip(NAMES, before[:7], strict=True):
                                p = words[r][:a]
                                assert p.count("E") == {"U": 2, "C": 0}.get(r, 1) * k, (
                                    r,
                                    k,
                                    p,
                                )
                            counts["before"] += 1
    return counts


DIGEST = "cb79dbd0c14f649cb6bf0f03f16614adeef32f9c8add2cd535d6fc3f3f3d802f"
EARLY = "69e72d305fa0c57e71b87a54163af7ecee1985c1144b29c421a0bbdb94172251"


def releases(mix, charts):
    ordinary = C["load"]("release.json.gz", DIGEST)
    early = C["load"]("early.json.gz", EARLY)
    expected = {
        (key, int(i), w)
        for key, cases in mix.items()
        for i, (_, runs) in cases.items()
        for w in runs
        if "G" in w
    }
    waits = Counter()
    changed = 0
    for full, rushed in zip(ordinary, early, strict=True):
        key, idx, word, records, books = full
        expected.remove((key, idx, word))
        assert full[:3] == rushed[:3]
        stops, archived, _ = mix[key][str(idx)][1][word]
        assert books == archived and len(books) == 14
        chart, labels, at = charts[key]
        words = C["decode"](chart, labels, books)
        shift = offsets(words)
        assert [k for k, _ in records] == [
            k for k, op in enumerate(word, 2) if op == "G"
        ]
        altered = books.copy()
        trial = bytearray.fromhex(books[4])
        for (k, sends), (j, early_sends) in zip(records, rushed[3], strict=True):
            assert k == j
            x, y = C["OLD"]["image"](C["BASE"]["OPENING"][idx], word[: k - 2])
            ns = dict(zip(NAMES, readings(shift, k), strict=True))
            assert list(ns.values()) == stops[5 * k - 3][:7]
            assert words["H"][ns["H"] - 1] == "e"
            assert words["U"][: ns["U"]].count("E") == 2 * k
            silent = ns["B"] == stops[5 * k - 4][2]
            assert silent == bool(x)
            expected_payers = ("BH" if x == y else "") + ("WC" if x else "")
            order = "".join(row[0] for row in sends)
            assert sorted(order) == sorted(expected_payers)
            for path in ("BH", "WC"):
                if path[0] in order:
                    assert order.index(path[0]) < order.index(path[1])
            control = {}
            for payer, sent, first, received in sends:
                r = dict(B="H", H="V", W="C", C="U")[payer]
                assert sent == ns[payer] + int(payer in "HC")
                assert received == ns[r]
                assert words[payer][sent] == r.lower() and words[r][received] == payer
                wait = received - first
                waits[payer, wait] += 1
                if payer == "B":
                    assert wait == x
                elif payer == "H":
                    assert wait in (1, 2)
                    assert all(t in "ED" for t in words["V"][first:received])
                    trial.insert(first, trial.pop(received))
                else:
                    assert wait == 0
                control[payer] = [sent, first, first if payer == "H" else received]
            assert len(early_sends) == len(control)
            assert {p: v for p, *v in early_sends} == control
        altered[4] = trial.hex()
        assert altered == rushed[4]
        changed += altered != books
        # Use the next uninterrupted P,S receipt groups at U itself.
        x, y = C["OLD"]["image"](C["BASE"]["OPENING"][idx], word)
        assert C["BASE"]["analyze"](
            bytes.fromhex(rushed[4][0]),
            chart[labels[0]][1],
            labels[1],
            at[2045],
            at[1941],
            len(word) + 2,
        ) == (1 - x, 1 - y)
    assert not expected and len(ordinary) == 408 and changed == 210
    assert waits == {
        ("B", 0): 108,
        ("B", 1): 108,
        ("H", 1): 144,
        ("H", 2): 72,
        ("W", 0): 216,
        ("C", 0): 216,
    }
    return waits


def check():
    orders = C["load"]("orders.json.gz", C["BASE"]["DIGEST"])
    mix = C["load"]("mix.json.gz", C["OLD"]["DIGEST"])
    charts = {}
    for key, (labels, _) in orders.items():
        level, _, flip = map(int, key.split("/"))
        chart, at = C["LAB"]["layout"](level, flip)[:2]
        charts[key] = chart, labels, at
    counts = lengths(orders, mix, charts)
    assert counts == dict(first=912, after=1848, before=768)
    return counts, releases(mix, charts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
