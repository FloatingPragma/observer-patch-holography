"""Stitch the original first-exit books on the homologous complete Level 1 ring.

The first excess stops at catcher 4. Point its ready door back to ring station
7 and admit one further unit: its issue returns work to 7 with the six ring
holdings and ready doors of the archived second launch from 7. The count stops
at the first subsequent ring-to-catcher payment. Catcher 4 retained a resident,
so a later continuation need not equal the first-exit archive. This is an
archive-derived Level 1 prediction; the continuous inquiry was acquired at 202.
"""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
LEVEL = runpy.run_path(str(PI / "joint/exit_charge/cyclic/levels/read.py"))
decode = LEVEL["PARENT"]["PRIOR"]["decode"]
load = LEVEL["load"]


def lookup(data, opening, source, shifts, small):
    sites = data["ring"] + data["rim"]
    pos = {u: i for i, u in enumerate(sites)}
    doors, slots = zip(
        *[[[pos.get(v) for v in col] for col in data["charts"][str(u)]] for u in sites]
    )
    physical = tuple((h + d) % 3 for h, d in zip(opening, shifts, strict=True))
    index = LEVEL["OPENINGS"].index(opening)
    group = str(source) if small else f"-1/{source}"
    return decode(data["cases"][group][index], -1, source, physical, doors, slots)


def verify_prefix(words, roster, path):
    remaining = {int(u): iter(bytes.fromhex(tape)) for u, tape in words.items()}
    for u, v in zip(path, path[1:]):
        out, inc = next(remaining[u]), next(remaining[v])
        assert 0 <= out < 3 and roster[str(u)][0][out] == v
        assert 3 <= inc < 6 and roster[str(v)][1][inc - 3] == u


def main():
    chart, ring, rim, shifts, old = LEVEL["mounting"]()
    small = load(PI / "joint/exit_charge/cyclic/levels/books.json.gz")
    assert small["ring"] == list(ring) and small["rim"] == list(rim)
    assert (rim[1], ring[1]) == (4, 7) and ring[1] in chart[rim[1]]
    follow = load(HERE / "books.json.gz")
    sites = old["ring"] + old["rim"]
    assert follow["ring"] + follow["rim"] == sites
    raw = []
    for data, shift, is_small in ((old, [0] * 6, False), (small, shifts, True)):
        answers = []
        for tail in product(range(3), repeat=3):
            opening = (0, 1, 2, *tail)
            for donor in range(3):
                capture = lookup(data, opening, donor, shift, is_small)
                assert capture == ([1, 7] if donor == 1 else [donor, 1, 7])
                used = Counter(capture[:-1])
                later = tuple((h + used[i]) % 3 for i, h in enumerate(opening))
                inquiry = lookup(data, later, 1, shift, is_small)
                assert inquiry[0] == 1 and inquiry[-1] >= 6
                key = "".join(map(str, opening)) + "/back"
                actual = follow["groups"][key][f"{donor}/0"]
                verify_prefix(
                    actual["capture"], follow["roster"], [sites[u] for u in capture]
                )
                verify_prefix(
                    actual["report"],
                    follow["roster"],
                    [sites[u] for u in (7, *inquiry)],
                )
                answers.append((donor, tuple(capture), tuple(inquiry)))
        raw.append(answers)
    assert raw[0] == raw[1] and len(raw[0]) == 81
    counts = Counter((s, p[-1] - 6) for s, _, p in raw[0])
    confusion = [
        [
            sum(counts[s, x] for x in range(6) if min(x, 2) == guess)
            for guess in range(3)
        ]
        for s in range(3)
    ]
    assert confusion == [[27, 0, 0], [0, 27, 0], [1, 0, 26]]
    assert sum(max(counts[s, x] for s in range(3)) for x in range(6)) == 80
    # The separate promoted-catcher Level 1 archive contains actual 4→7
    # tickets, although its funding and openings differ from this protocol.
    static = runpy.run_path(str(PI / "photon/static_response/read.py"))
    other = static["read_archive"]("small.json.gz")[0]
    assert any((7, 1) in zip(p, p[1:]) for p in other["far/1"])
    print("Complete Level 1 and physical Level 202:", confusion, "optimal 80/81.")


if __name__ == "__main__":
    main()
