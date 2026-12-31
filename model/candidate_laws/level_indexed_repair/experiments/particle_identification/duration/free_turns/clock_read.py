"""Two directly observed returns, calibrated paths, and withheld receiver books."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "remote_check.py"))
C, P = M["C"], M["P"]
add = P["add"]
STATIONS = {0, 5, 12, 14, 27, 31, 44, 46, 67, 69, 71, 96}
ROUTES = {
    12: [(27, 44, 1), (44, 27, 1), (27, 46, 1), (46, 31, 1), (31, 46, 1),
         (46, 27, 1), (27, 12, 1), (12, 5, 1), (5, 14, 1), (14, 5, 1), (5, 0, 1),
         (0, 5, 1), (5, 12, 1), (12, 27, 2), (27, 44, 2)],
    44: [(27, 44, 1), (44, 67, 1), (67, 44, 1), (44, 27, 2), (27, 12, 1),
         (12, 27, 1), (27, 44, 2)],
}
PREDICT = {12: (1, 3, [67]), 44: (3, 6, [69, 67])}
PILOT = set(M["EXPECTED"])


def charge(chart, books, buyer):
    """Allow a separate handling response where the lab buys the release."""
    for a, b, h, group in P["passages"](chart, books, STATIONS, True):
        yield a, b, (*h, buyer if h[1] == buyer else -1), group


def trace(edges, route):
    index = {(a, b): k for a, b, k, _ in edges}
    return tuple(index.get((a, b)) for a, b in zip(route, route[1:]))


def equal(fit, terms, standard, count):
    assert terms and None not in terms
    return fit.implies(add(dict(Counter(terms)), dict(Counter(standard)), -count))


def purchases():
    data = C["R"]["load"]("range_pulses.json.gz",
                           "aac2af329ea6427a07186d5a8d5053e20b9096693204add1808e1288d5c552f5")
    return M["read_chart"](data), data["panels"]


def calibrate(chart, panels):
    pulses = panels["97"]
    readings = []
    for buyer in (46, 5):
        row = pulses[str(buyer)]
        assert row["purchase"][::2] == [buyer, 97]
        readings.append(list(charge(chart, row["books"], buyer)))
    at44 = trace(readings[0], [(27, 44, 2), (44, 27, 1), (27, 44, 3)])
    at14 = trace(readings[1], [(5, 14, 1), (14, 5, 1), (5, 14, 2)])
    assert None not in at44 + at14
    fit = P["Calibration"](*readings)
    assert len(fit.basis) == 413 and equal(fit, at44, at14, 1)
    reference = {}
    singles = [P["Calibration"](p) for p in readings]
    for buyer, payer, count in ((10, 12, 7), (69, 44, 3)):
        raw = panels["6"][str(buyer)]["books"]
        terms = trace(charge(chart, raw, buyer), ROUTES[payer])
        assert all(equal(fit, terms, unit, count) for unit in (at44, at14))
        assert not any(equal(c, terms, unit, count) for c in singles for unit in (at44, at14))
        assert not any(equal(c, at44, at14, 1) for c in singles)
        reference[payer] = terms
    return fit, at44, at14, reference


def first_call(chart, raw):
    for op in bytes.fromhex(raw):
        if op >= 3:
            return chart[27][1][op-3]
        if chart[27][0][op] == 44:
            return None
    return None


def outcome(chart, raw):
    payers = [chart[44][1][op-3] for op in bytes.fromhex(raw) if op >= 3]
    indices = [i for i, payer in enumerate(payers, 1) if payer == 27]
    if len(indices) >= 2:
        i, j = indices[:2]
        return i, j, payers[i:j-1]
    return None


def joined(case, key, at):
    return case["prior"]["books"].get(at, "") + case[key]["books"].get(at, "")


def main():
    chart, panels = purchases()
    fit, at44, at14, reference = calibrate(chart, panels)
    occupied, first = M["learn"](chart, panels)
    target = (27, 44, 2)
    pasts = {k: M["past"](chart, panels["6"][k]["books"], target) for k in ("10", "69")}
    assert [len(pasts[k]) for k in ("10", "69")] == [20, 11]
    data = C["R"]["load"]("two_clocks.json.gz",
                           "38d698be4412ed8d3192e2fbadad77bb78951cd8b7d8e89407b15182644e693d")
    for v, ports in M["read_chart"](data).items():
        assert chart.setdefault(v, ports) == ports
    assert set(map(int, data["cases"])) == set(occupied)
    score, primary = Counter(), Counter()
    changes, different, shorter, misses = set(), set(), set(), set()
    for k, case in data["cases"].items():
        z = int(k)
        prior = case["prior"]
        assert prior["purchase"][::2] == [z, 1]
        forecast = M["follow"](z, chart, occupied, first, Counter())
        assert M["counts"](chart, prior["books"]) == forecast
        for key in ("10", "69"):
            trial = case[key]
            assert trial["purchase"][::2] == [int(key), 6]
            # The caller sees the continuous book at 27. No new cut at the second purchase.
            call = first_call(chart, joined(case, key, "27"))
            actual = outcome(chart, joined(case, key, "44"))
            verdict = "silent" if call not in PREDICT else "hit" if PREDICT[call] == actual else "miss"
            score[key == "69" and z in PILOT, verdict] += 1
            if verdict == "miss":
                misses.add((z, key))
            books = trial["books"]
            if not set(pasts[key]).isdisjoint({z, *forecast}):
                continue
            assert set(pasts[key]).isdisjoint(set(map(int, prior["books"])))
            assert trial["purchase"] == panels["6"][key]["purchase"]
            assert call == (12 if key == "10" else 44) and verdict == "hit"
            primary[key] += 1
            if M["past"](chart, books, target) != pasts[key]:
                changes.add((z, key))
            edges = list(charge(chart, books, int(key)))
            terms = trace(edges, ROUTES[call])
            if terms != reference[call]:
                different.add((z, key))
            count = 7 if call == 12 else 3
            if None in terms:
                # After scoring the failure, test the shorter path that skips 0.
                shorter.add((z, key))
                terms = trace(edges, ROUTES[12][:10] + ROUTES[12][12:])
                count = 6
            assert all(equal(fit, terms, unit, count) for unit in (at44, at14))
    assert primary == {"10": 196, "69": 204}
    assert changes == {(i, "10") for i in (21, 59, 61, 63, 86, 88)}
    assert different == {(i, "10") for i in (21, 61, 86)}
    assert shorter == {(21, "10")}
    assert misses == {(12, "10"), (12, "69")}
    assert score == {(False, "silent"): 113, (False, "hit"): 422, (False, "miss"): 2,
                     (True, "hit"): 6, (True, "silent"): 1}
    pair = data["cases"]
    for u in ("27", "44"):
        assert joined(pair["21"], "10", u) == joined(pair["307"], "10", u)
    print(primary, score, shorter)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
