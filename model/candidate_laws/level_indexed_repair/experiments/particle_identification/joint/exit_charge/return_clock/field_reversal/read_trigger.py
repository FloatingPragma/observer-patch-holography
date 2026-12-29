"""Check the paid causal chain from a launch to the chosen polarity and the next capture."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READ = runpy.run_path(str(HERE / "read.py"))
RETURN, CAL = READ["RETURN"], READ["CAL"]
tickets, face_value = READ["tickets"], READ["face_value"]


def audit(data):
    ring, rim, roster = (data[k] for k in ("ring", "rim", "roster"))
    q = dict(zip(ring + rim, RETURN["effective_meter"](ring + rim), strict=True))
    offset = {u: [0, 0, 0] for u in rim}
    for u in ring:
        terms = [0]
        for v in roster[str(u)][0]:
            terms.append(terms[-1] + q[u] - q[v])
        assert terms.pop() == 0
        offset[u] = terms

    def books_and_prices(row):
        traffic, receives = Counter(), Counter()
        panels = {}
        legs = []

        def apply(books):
            paid = tickets(books, roster)
            traffic.update(paid)
            for (_, v), n in paid.items():
                receives[v] += n
            return paid

        for j, step in enumerate(row["events"], 1):
            legs.append(apply(step["books"]))
            for name, entry in row["panels"].items():
                if entry["at"] == j:
                    panels[name] = CAL["PRICES"](
                        entry["prices"], roster, traffic, receives
                    )
        flight = []
        for step in row["flight"]:
            flight.append(apply(step["books"]))
            panels[f"free{len(flight)}"] = CAL["PRICES"](
                step["prices"], roster, traffic, receives
            )
        return legs, panels, flight

    expected = {
        f"{i}/{mode}/{arm}"
        for i in (0, 3)
        for mode in ("off", "+", "-")
        for arm in (
            "science",
            "marker_only",
            *(("no_marker",) if mode != "off" else ()),
        )
    }
    assert data["cases"].keys() == expected
    for i in (0, 3):
        a, mid, tip = ring[i : i + 3]
        switch, outer = rim[i], rim[i + 2]
        long, short = data["paths"][str(i)]
        assert set(long).isdisjoint(short) and set(long + short).isdisjoint(
            {a, mid, tip, outer, switch}
        )
        assert len(short) == 5 and len(long) == 10
        faces = data["faces"][i // 3]
        prepared_stocks = {}
        initial_gates = {}
        for mode in ("off", "+", "-"):
            panels = {}
            gate, end, other = (
                (long[-1], tip, outer) if mode == "+" else (short[-1], outer, tip)
            )
            for arm in (
                "science",
                "marker_only",
                *(("no_marker",) if mode != "off" else ()),
            ):
                row = data["cases"][f"{i}/{mode}/{arm}"]
                legs, profiles, flight = books_and_prices(row)
                # Each specified transfer is one complete pair of observer books.
                want = []
                if arm != "marker_only":
                    want.append(([a], a, mid))
                if arm == "no_marker":
                    assert legs == [{(a, mid): 1}, {}, {}, {}, {}]
                    assert [
                        (r["grants"], r["payer"], r["status"]) for r in row["events"]
                    ] == [
                        ([a], a, 0),
                        ([], a, 8),
                        ([], switch, 8),
                        ([gate], gate, 8),
                        ([end], end, 8),
                    ]
                    assert flight == [] and profiles.keys() == {"blocked"}
                    continue
                want.append(([a], a, switch))
                for k, path in enumerate((short, long)):
                    want.append(([switch] if k else [], switch, path[0]))
                    for u, v in zip(path, path[1:]):
                        want.append(([], u, v))
                marker_end = len(want)
                if mode == "off":
                    want.append(([tip, outer], None, None))
                else:
                    want.extend([([gate], gate, end), ([end], end, other)])
                assert legs == [
                    {(u, v): 1} if u is not None else {} for _, u, v in want
                ]
                assert [
                    (s["grants"], s["payer"], s["status"]) for s in row["events"]
                ] == [(g, u, 0 if u is not None else None) for g, u, _ in want]
                assert row["panels"]["gates"]["at"] == marker_end
                assert row["panels"]["prepared"]["at"] == len(want)
                assert (
                    profiles["gates"][long[-1]][0]
                    == profiles["gates"][short[-1]][0]
                    == 1
                )
                assert profiles["gates"][tip][0] == profiles["gates"][outer][0] == 0
                assert (
                    initial_gates.setdefault(arm, profiles["gates"])
                    == profiles["gates"]
                )
                if mode != "off":
                    before = profiles["before_field"]
                    assert row["panels"]["before_field"]["at"] == len(want) - 1
                    assert before[end][0] == 1 and before[other][0] == 0
                    hands = [
                        {u: h for u, (_, h) in p.items()}
                        for p in (before, profiles["prepared"])
                    ]
                    delta = [
                        face_value(loop, hands[1], roster)
                        - face_value(loop, hands[0], roster)
                        for loop in faces
                    ]
                    assert delta == ([-1, 1] if mode == "+" else [1, -1])
                stocks = {u: n for u, (n, h) in profiles["prepared"].items()}
                assert prepared_stocks.setdefault(arm, stocks) == stocks
                assert stocks[tip] == stocks[outer] == 1 and stocks[mid] == 1 + (
                    arm == "science"
                )
                dst = mid if mode == "+" else outer
                assert flight == (
                    [{(mid, tip): 1}, {(tip, dst): 1}] if arm == "science" else [{}, {}]
                )
                panels[arm] = profiles
            # Same prices and ready doors after the marker-only launch, except for
            # the one science unit followed on the published meter at each cut.
            for cut in ("gates", "prepared", "free1", "free2"):
                left, right = (panels[arm][cut] for arm in ("science", "marker_only"))
                work = {u: left[u][0] - right[u][0] for u in left}
                assert work == {
                    u: int(
                        u
                        == (
                            mid
                            if cut in ("gates", "prepared")
                            else tip
                            if cut == "free1"
                            else mid
                            if mode == "+"
                            else outer
                        )
                    )
                    for u in left
                }
                signed = {
                    u: work[u] * q[u] + offset[u][left[u][1]] - offset[u][right[u][1]]
                    for u in q
                }
                s = q[mid]
                answer = (
                    {mid: s}
                    if cut in ("gates", "prepared")
                    else {tip: s}
                    if cut == "free1"
                    else ({mid: s} if mode == "+" else {tip: -2 * s, outer: 3 * s})
                )
                assert {u: z for u, z in signed.items() if z} == answer
    print(
        "Both signs: two marked routes (5 and 10 stations) connect the opening issue to both choice gates."
    )
    print(
        "With two final grants, opposite paid seam orientations give returns 1/0 at identical holdings."
    )
    print(
        "Field-only blanks have no later payout. Withhold the source marker and neither gate can actuate."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit(RETURN["load"](HERE / "triggered.json.gz"))
