"""Read bilateral science books against the older physical exit and task standards."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
FIELD = runpy.run_path(str(PI / "joint/collective_field/read.py"))
RET = runpy.run_path(str(PI / "joint/exit_charge/return_clock/read.py"))
CYC = runpy.run_path(str(PI / "joint/exit_charge/cyclic/read.py"))


def end_stock(start, paid):
    result = start.copy()
    for (u, v), n in paid.items():
        result[u] -= n
        result[v] += n
    return result


def main():
    d = FIELD["load"](HERE / "books.json.gz")
    r, v, t, remote = d["ring"], d["rim"], d["rim"][1], d["target"]
    roster = d["roster"]
    meter = dict(zip(r + v, RET["effective_meter"](r + v), strict=True))
    assert all(meter[x] == Fraction(1, 3) for x in [*r[:3], t])
    old = FIELD["load"](PI / "charge/buried_target/books.json.gz")
    assert [old["ring"], old["rim"]] == [r, v]
    _, _, step, exit_at = CYC["calibration"](old)
    histogram = Counter()
    confusion = Counter()
    exits_by_source = Counter()
    total = panels = 0
    for tail in product(range(3), repeat=3):
        opening = (0, 1, 2, *tail)
        key = "".join(map(str, opening))
        for mode in ("out", "back"):
            rows = d["groups"][key + "/" + mode]
            arms = []
            for s in range(3):
                a, b = (rows[f"{s}/{i}"] for i in (0, 1))
                assert a["report"] == b["report"]
                post = []
                for preset, row in enumerate((a, b)):
                    total += 1
                    source = 1 if preset else s
                    route = [r[1], t] if source == 1 else [r[source], r[1], t]
                    assert row["blank"] == {}
                    local, _ = FIELD["read_books"](row["capture"], roster)
                    assert local[t] == [("in", r[1], 0)]
                    cap = FIELD["tickets"](row["capture"], roster)
                    assert cap == Counter(zip(route, route[1:]))
                    # Each transfer between two equal-gain sites moves the whole increment.
                    assert all(meter[u] == meter[t] for u in route)
                    cold = Counter(r)
                    captured = end_stock(cold + Counter([r[source]]), cap)
                    assert captured == cold + Counter([t])
                    h = list(opening)
                    if preset and s != 1:
                        h[s] = (h[s] + 1) % 3
                    cold_h = h.copy()
                    for (u, _), n in cap.items():
                        j = r.index(u)
                        h[j] = (h[j] + n) % 3
                    post.append(tuple(h))
                    paid = FIELD["tickets"](row["report"], roster)
                    if mode == "out":
                        assert paid == {(t, remote): 1}
                    else:
                        assert paid[t, r[1]] == 1
                        hits = list(
                            (
                                Counter({i: paid[r[i], v[i]] for i in range(6)})
                            ).elements()
                        )
                        assert hits == [exit_at[step[opening, s], 1]]
                        if not preset:
                            arms.extend(hits)
                            x = hits[0]
                            confusion[s, min(x, 2)] += 1
                            exits_by_source[s, x] += 1
                    if tail not in ((0, 0, 0), (0, 0, 1)):
                        assert "prices" not in row
                        continue
                    panels += 4
                    end = end_stock(captured + Counter([t]), paid)
                    stages = [cold, captured, cold + Counter([t]), end]
                    for number, (panel, stock) in enumerate(
                        zip(row["prices"], stages, strict=True)
                    ):
                        assert set(map(int, panel)) == {*r[:3], t, remote}
                        for site, price in panel.items():
                            u = int(site)
                            n, hand = FIELD["price"](price, roster, u)
                            assert n == stock[u]
                            if u in r:
                                j = r.index(u)
                                expected = cold_h[j] if number in (0, 2) else h[j]
                                if number == 3:
                                    expected += sum(
                                        n
                                        for (payer, _), n in paid.items()
                                        if payer == u
                                    )
                                assert hand == expected % 3
                    if mode == "out":
                        assert end - stages[2] == Counter([remote])
                        assert not stages[2] - end
                assert post == [step[opening, s]] * 2
            if mode == "back":
                histogram[tuple(arms)] += 1
    assert total == 324 and panels == 96 and len(d["groups"]) == 54
    assert histogram == {
        (0, 1, 3): 12,
        (0, 1, 2): 9,
        (0, 1, 4): 4,
        (0, 1, 0): 1,
        (0, 1, 5): 1,
    }
    assert confusion == {(0, 0): 27, (1, 1): 27, (2, 0): 1, (2, 2): 26}
    optimum = sum(max(exits_by_source[s, x] for s in range(3)) for x in range(6))
    assert optimum == 80
    print(
        f"324 funded arms, 324 blank inquiries and {panels} five-station price panels."
    )
    print(
        f"All captures pay {r[1]} -> {t} on its credit 1, with real calibrated increment +1/3."
    )
    print(
        f"Outward: one receipt at {remote}, source decoding 27/81. Returning: first exit decodes 80/81."
    )
    print(
        "All 162 preset reports equal the real comparisons, with a common science donor on every preset."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
