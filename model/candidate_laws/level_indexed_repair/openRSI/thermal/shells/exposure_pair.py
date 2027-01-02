"""Equal-exposure controls on receipt sectors at 5170. See EXPOSURE_PAIR.md."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
E = run_path(
    str(
        LAW
        / "openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/read.py"
    )
)
BRIGHT = run_path(str(LAW / "three_phase.py"))["bright"]
A = 5170
DATES = {
    4945: (0, 4, 7, 49, 54, 57),
    4947: (0, 1, 4, 50, 51, 54),
    5172: (0, 1, 4, 53, 54, 57),
    5403: (0, 1, 4, 54, 55, 58),
    3892: (0, 6, 8, 54, 61, 63),
}


def sector(credit):
    [k] = [z for z in range(3) if BRIGHT(0, credit, 1, z)]
    return k


def check():
    # Use the existing checks of the grouped replies and split arms.
    lab = E["LAB"]
    _, links, _, book, start, centres, _, _ = lab["settings"]()
    all_centres, edges = lab["extended"](links)
    E["verify"](links, start, centres, sorted(set(all_centres) - set(centres)))
    gaps = E["decomposition"](edges)
    assert sum(book[A][3:]) == 215
    relay = run_path(str(HERE / "relay_pair.py"))
    panels = E["archive"](HERE / "relay_pair.json.gz", relay["DIGEST"])
    assert len(panels) == 2
    for rev, panel in enumerate(panels):
        reports = {}
        for h, rows in panel:
            if h not in DATES:
                continue
            [(raw, packets)] = [(bytes.fromhex(w), p) for u, w, p in rows if u == A]
            assert len(raw) == 12 and len(packets) == 6
            reports[h] = raw, packets
            assert [x[0] for x in packets[1:]] == [gaps[h, A, j][-2] for j in range(5)]
            slots = sorted(links[A], reverse=bool(rev))
            assert [x[0] for x in packets] == [slots[k % 8 - 3] for k in raw[::2]]
            assert [len(gaps[h, A, j]) - 1 for j in range(5)] == [
                2 * (b - a) for a, b in pairwise(DATES[h])
            ]
        assert reports[4947] == reports[5172] == reports[5403] == reports[3892]
        direct = reports[4945][1]
        via = reports[4947][1]
        assert [p[0] for p in via] == [5401, 4947, 4945] * 2
        assert [DATES[h][3:] for h in (5403, 5172, 4947)] == [
            (54, 55, 58),
            (53, 54, 57),
            (50, 51, 54),
        ]
        assert direct[0] == via[0] and direct[0][0] == 5401
        assert direct[1] == via[2] and direct[1][0] == 4945
        assert via[1][0] == 4947
        assert (sector(217), sector(218)) == (1, 2)
        assert [sector(k) for k in (219, 220, 221)] == [0, 1, 2]

    # A single half-ring comparison suffices for the short control.
    short = gaps[4945, A, 0]
    long = gaps[4947, A, 0] + gaps[4947, A, 1][1:]
    assert short[:2] == long[:2] == [A, 4947]
    assert short[4:] == long[4:] == [4724, 4945, 5166, 4945, A]
    assert short[1:5] == [4947, 4726, 4511, 4724]
    assert long[1:5] == [4947, A, 4945, 4724]
    assert tuple(short[1:5] + long[2:4][::-1]) in [
        r for r, case, _ in lab["courses"](links, start) if case == "full"
    ]
    assert [gaps[4947, A, j] for j in range(2)] == [gaps[5172, A, j] for j in range(2)]

    # Directed imbalances vanish for all four complete 54 R comparisons.
    weights = {}
    for h, n in ((5403, 3), (3892, 3), (5172, 4), (4947, 5)):
        path = [A] + [v for j in range(n) for v in gaps[h, A, j][1:]]
        weights[h] = E["weights"](path)
        assert sum(weights[h].values()) == 54
    assert weights[5403] - weights[5172] == Counter({(5403, 5638): 1})
    assert weights[5172] - weights[5403] == Counter({(4947, A): 1})
    assert sum((weights[4947] - weights[5172]).values()) == 3
    print(
        "5170, both priorities. Equal stop packets at 4 R, all three sectors at 54 R."
    )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
