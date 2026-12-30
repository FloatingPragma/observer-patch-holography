"""Date the first decodable message and first mechanical difference from local books."""

from collections import deque
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OBSERVERS = (64157, 62751, 62737, 63159)
SOURCE = 65180
GEOMETRY = run_path(str(HERE.parents[3] / "particle_identification/levels.py"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def distances():
    seen = {SOURCE: 0}
    todo = deque(seen)
    while not all(v in seen for v in OBSERVERS):
        u = todo.popleft()
        for k in range(3):
            v = GEOMETRY["door"](202, u, k)[0]
            if v not in seen and not GEOMETRY["drains"](202, v):
                seen[v] = seen[u] + 1
                todo.append(v)
    return tuple(seen[v] for v in OBSERVERS)


def book(row, u):
    return bytes.fromhex(row["books"][str(u)]["book"])


def codes(word):
    return bytes(w % 8 for w in word)


def intake(row, u):
    own = row["books"][str(u)]
    return 3 + own["inlets"].index(row["clocks"][str(u)])


def contact(row, u, issue, v, receipt):
    a, b = book(row, u), book(row, v)
    aa, bb = a[issue - 1], b[receipt - 1]
    assert aa % 8 < 3 and 3 <= bb % 8 < 6 and aa // 8 == bb // 8
    assert row["books"][str(u)]["doors"][aa % 8] == v
    assert row["books"][str(v)]["inlets"][bb % 8 - 3] == u
    assert codes(a[:issue]).count(aa % 8) == codes(b[:receipt]).count(bb % 8)
    return aa // 8


def source(row, arm, tagged, d):
    src, clock, cut, old_credit = row["source"]
    assert src == SOURCE and clock == 65183 and row["masks_removed"] == 0
    prefix = codes(book(row, src)[:cut])
    slot = 3 + row["books"][str(src)]["inlets"].index(clock)
    assert prefix.count(slot) == d and sum(w >= 3 for w in prefix) == old_credit
    routes = {
        "left": [65158, 65157, src],
        "right": [64140, 65171, src],
    }
    sequence = {
        "both": ("left", "right"),
        "swapped": ("right", "left"),
        "blank": (),
        "left": ("left",),
        "right": ("right",),
    }[arm]
    expected = [
        (u, v, (1 if k == "left" else 2) if tagged else 0)
        for k in sequence
        for u, v in zip(routes[k], routes[k][1:])
    ]
    for (u, v, mark), (payer, payee, aa, bb, deb, cred) in zip(
        expected, row["prep"], strict=True
    ):
        assert (int(payer), int(payee)) == (u, v)
        hu, hv = book(row, u), book(row, v)
        si = next(
            i
            for n, i in enumerate((j for j, w in enumerate(hu, 1) if w % 8 < 3), 1)
            if n == deb
        )
        ri = next(
            i
            for n, i in enumerate((j for j, w in enumerate(hv, 1) if w % 8 >= 3), 1)
            if n == cred
        )
        assert (hu[si - 1], hv[ri - 1]) == (aa, bb)
        assert contact(row, u, si, v, ri) == mark
    if tagged:
        assert row["endpoint_pages"][str(src)] == [src, old_credit + 2]
    return old_credit + 2


def first_difference(plain, other):
    return next(j for j, (u, v) in enumerate(zip(plain, other), 1) if u != v)


def crest(plain, motor):
    group = []
    for j, w in enumerate(plain, 1):
        if w < 3:
            if len(group) == 3:
                assert set(group) == {3, 4, 5} and motor in group
                return j
            group = []
        else:
            group.append(w)
    return None


def first_message(row, u, bit):
    return next(i for i, w in enumerate(book(row, u), 1) if w % 8 >= 3 and w // 8 & bit)


def trace_message(row, u, kind, bit, cut):
    trace = row["witnesses"][kind][str(u)]
    prev, local = SOURCE, cut
    for h, issue, v, receipt in trace:
        assert h == prev and issue > local
        ink = contact(row, h, issue, v, receipt)
        if kind == "bit":
            assert ink & bit and (h == SOURCE or local == first_message(row, h, bit))
        else:
            assert ink & 3 == 3
        prev, local = v, receipt
    assert prev == u
    return local


def check_domain(key, rows, reference):
    stripe, _, _, delay = map(int, key.split("/"))
    assert set(rows) == {
        "blank",
        "left",
        "right",
        "both",
        "swapped",
        "seal_only",
        "both/8/0",
        "both/16/0",
        "both/8/1",
        "both/16/1",
        "swapped/8/0",
    }
    dates = {}
    for label, row in rows.items():
        arm = label.split("/")[0] if label != "seal_only" else "both"
        ref = reference[arm]
        for k, r in row["books"].items():
            if k in ref["pages"]:
                assert codes(bytes.fromhex(r["book"])) == bytes.fromhex(ref["pages"][k])
        assert {str(u): c for u, c in ref["stations"][:4]} == row["clocks"]
        encoded = "/" in label
        origin = source(row, arm, encoded or label == "seal_only", delay)
        if not encoded:
            assert not row["stages"] and not row["bit_layers"]
        else:
            _, symbol, timing = label.split("/")
            bit, late = int(symbol), int(timing)
            debit, cred = row["stages"]["choice"]
            assert (debit, cred) == (3 * (delay + late), origin)
            assert row["stages"]["choice_layer"] == ref["trigger"][-1] + late
        for j, u in enumerate(OBSERVERS):
            plain = codes(book(row, u))
            if label == "seal_only":
                assert row["witnesses"]["seal"][str(u)] is None
                author, credit = row["endpoint_pages"][str(u)]
                assert author == u
                # Following the exact two-mark union rule, the first local
                # receipt completing both bits writes this site's own original.
                mask = seen = 0
                for w in book(row, u):
                    if w % 8 >= 3:
                        mask |= w // 8
                        seen += 1
                        if mask == 3:
                            break
                assert mask == 3 and seen == credit
            if not encoded:
                continue
            first = first_message(row, u, bit)
            assert first == trace_message(row, u, "bit", bit, debit + cred)
            assert (
                first == ((17, 27, 29, 35) if late else (9, 17, 23, 29))[j] + 6 * delay
            )
            assert (book(row, u)[first - 1] // 8) & (8 + 16) == bit
            if late:
                assert row["witnesses"]["seal"][str(u)] is None
                assert row["endpoint_pages"][str(u)][0] == u
            else:
                assert trace_message(row, u, "seal", bit, row["source"][2] + 2) == first
                assert row["endpoint_pages"][str(u)] == [SOURCE, origin]
                assert (
                    row["bit_layers"][str(u)],
                    len(row["witnesses"]["bit"][str(u)]),
                ) == ((5, 5), (11, 9), (15, 13), (19, 17))[j]
            dates[label, u] = first
        assert row["source"] == rows["blank"]["source"]
    for u in OBSERVERS:
        scored = rows["both"]
        plain = codes(book(scored, u))
        motor = intake(scored, u)
        j = OBSERVERS.index(u)
        for late in (0, 1):
            a, b = (rows[f"both/{bit}/{late}"] for bit in (8, 16))
            i = dates[f"both/8/{late}", u]
            assert (
                first_difference(book(a, u), book(b, u))
                == i
                == dates[f"both/16/{late}", u]
            )
            assert codes(book(a, u)) == codes(book(b, u)) == plain
        mechanical = {
            first_difference(plain, codes(book(rows[arm], u)))
            for arm in ("left", "right", "blank")
        }
        m = (9, 19, 31, 43)[j] + 6 * delay
        assert mechanical == {m}
        # A local prefix after h ordinary half-services depends only on the
        # h-neighbourhood of its home (plus the separately bounded source prep).
        dist = (5, 7, 11, 15)[j]
        late_shot = rows["both/8/1"]
        later_radius = (
            dist + late_shot["stages"]["choice_layer"] + late_shot["bit_layers"][str(u)]
        )
        assert later_radius == (16, 24, 30, 38)[j] + 4 * delay
        layers = []
        for arm in ("both", "left", "right", "blank"):
            ref = reference[arm]
            cut_layer = ref["trigger"][-1]
            layers.append(
                cut_layer
                + next(
                    n
                    for n, lengths in enumerate(ref["lengths"], 1)
                    if lengths[str(u)] >= m
                )
            )
        assert dist + max(layers) == (11, 20, 32, 44)[j] + 4 * delay
        assert plain == codes(book(rows["swapped"], u))
        closing = crest(plain, motor)
        assert closing == (
            None
            if (j == 3 and delay and stripe == 44)
            else (10, 22, 34, 46)[j] + 6 * delay
        )
        if closing is not None:
            assert plain[:closing].count(motor) == 2 * (j + 1) + delay
        assert dates["both/8/0", u] <= m
        if j >= 2:
            assert dates["both/8/1", u] < m
    print(
        key,
        "early and late source choices, both branch orders, four local mechanical comparisons passed.",
    )


def main():
    raw = load(HERE / "books.json.gz")
    old = load(HERE.parent / "loop_response/release.json.gz")["extended"]
    assert set(raw) == {
        f"{base}/{d}" for base in ("44/47/0", "44/51/1", "68/75/0") for d in (0, 1)
    }
    assert distances() == (5, 7, 11, 15)
    for key, rows in raw.items():
        check_domain(key, rows, old[key + "/0"])
    print(
        "Held receiver 63159 reads later source choice at entry 35 or 41, before joint traffic at 43 or 49."
    )


if __name__ == "__main__":
    assert __debug__
    main()
