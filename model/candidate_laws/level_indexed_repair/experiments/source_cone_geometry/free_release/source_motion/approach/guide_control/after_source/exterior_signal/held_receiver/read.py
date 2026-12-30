"""Score the sealed third-station forecast against bilateral tickets and work purchases."""

from bisect import bisect_left
from fractions import Fraction as F
from graphlib import TopologicalSorter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "forecast.py"))
B = run_path(str(HERE.parent / "read.py"))
OPT = B["OPT"]
M = B["M"]
LOAD = B["LOAD"]


def allowed_phase(fixed, variable, order):
    """Sharp bounds when every free signal date gets the same offset."""
    low, high = None, None
    before = {}
    for site in TopologicalSorter(order).static_order():
        prior = {}
        for p in order[site]:
            for group, d in before[p].items():
                if group not in prior or d > prior[group]:
                    prior[group] = d
        if site in fixed:
            kind = site in variable
            date = fixed[site]
            for group, earliest in prior.items():
                if kind == group:
                    if date <= earliest:
                        return None
                elif kind:
                    lower = earliest - date
                    low = lower if low is None else max(low, lower)
                else:
                    upper = date - earliest
                    high = upper if high is None else min(high, upper)
            prior = {kind: date}
        before[site] = prior
    if low is not None and high is not None and low >= high:
        return None
    return low, high


def check_tetrahedron(d, v, a, b, c):
    # The exact Gram determinant and its two-dimensional leading minor
    # certify a nondegenerate Euclidean realization of all six lengths.
    others = (a, b, c)
    g = [[(d[v, x] + d[v, y] - d[x, y]) / 2 for x in others] for y in others]
    assert g[0][0] > 0 and g[0][0] * g[1][1] > g[0][1] ** 2
    det = sum(
        g[0][k]
        * (
            g[1][(k + 1) % 3] * g[2][(k + 2) % 3]
            - g[1][(k + 2) % 3] * g[2][(k + 1) % 3]
        )
        for k in range(3)
    )
    assert det > 0


def score(width, base, survey, pre):
    rig = base["trials"]["ring"]
    fore = P["predictions"](pre)
    if width == "18":
        assert all(not any(test["loss"].values()) for test in fore.values())
    chart = base["roster"]
    c = base["ring"][0]
    v, relay, payer = (rig[k] for k in ("receiver", "relay", "payer"))
    assert (
        v == pre["trials"]["ring"]["receiver"]
        and rig["fill"] == pre["trials"]["ring"]["fill"]
    )
    assert (v % 1000000, relay % 1000000, payer % 1000000) == (788054, 788049, 788148)
    recorded = {}
    outcomes = {}
    for arm, t in rig["trials"].items():
        ref = {"refill": "on", "quiet": "fill", "silent": "on"}.get(arm, arm)
        expected_source = arm not in ("off", "fill", "quiet")
        assert M["flight"](c, t["drive"], chart) == (
            base["ring"] if expected_source else [c]
        )
        for key, row in t["books"].items():
            e, launch = map(int, key.split("/"))
            forecast = fore[ref, e]
            events, tickets, order = OPT["books"](row["prior"], row["words"], chart)
            ignore = {u for u in tickets if u[0] == payer}
            assert len(ignore) == 3 * 29
            for label, h, peer, i, j in row["retired"]:
                assert label in ("request side", "clock link", "motor relay")
                assert (h, i) not in ignore and tickets[h, i] == (peer, j)
                ignore.add((h, i))
            marks = sorted(
                (v, j)
                for label, h, peer, i, j in row["retired"]
                if label == "motor relay" and (h, peer) == (relay, v)
            )
            assert len(marks) == 29
            request = []
            for h, peer, i, j in row["request"]:
                assert (h, i) not in ignore and tickets[h, i] == (peer, j)
                assert events[h, i] // 8 & 16
                ignore.add((h, i))
                request.append(((h, i), (peer, j)))
            assert [v] + [j[0] for _, j in request] == rig["requests"][str(e)]
            assert bisect_left(marks, request[0][0]) == launch
            assert all(
                u[0] == j[0] and j[1] < u[1]
                for (_, j), (u, _) in zip(request, request[1:])
            )
            flight = OPT["ordinary"](e, tickets, ignore)
            assert ignore | {u for u, _ in flight} == set(tickets)
            expected_price = 2 if arm in ("off", "drop") else 1
            assert [len(b) - 1 for b in row["closing_bids"]] == [2, expected_price]
            if arm in ("drop", "fill"):
                sw = row["switches"]
                assert len(sw) == 1 and (v, sw[0][0]) == marks[1]
                other = rig["trials"]["off" if arm == "fill" else "on"]["books"][key]
                assert all(
                    other[field] == row[field]
                    for field in ("words", "prior", "request", "retired")
                )
            else:
                assert not row["switches"]
            if arm == "silent":
                assert not flight
                continue
            path = [e] + [n[0] for _, n in flight]
            assert (
                request[-1][1][1] < flight[0][0][1]
                and request[-1][1][0] == flight[0][0][0] == e
            )
            assert all(events[u] // 8 & 8 for u, _ in flight)
            assert all(
                u[0] == j[0] and j[1] < u[1]
                for (_, j), (u, _) in zip(flight, flight[1:])
            )
            assert path == forecast["path"], (arm, key, [h % 1000000 for h in path])
            assert not {payer, 25, c}.intersection(path)
            fixed = {node: F(j) for j, node in enumerate(marks, 1)}
            for j, (u, z) in enumerate(request):
                fixed[u] = launch + F(1, 16) + j * F(1, 32)
                fixed[z] = fixed[u] + F(1, 64)
            for j, (u, z) in enumerate(flight):
                fixed[u] = launch + F(3, 8) + j * F(1, 2)
                fixed[z] = fixed[u] + F(1, 4)
            # The earlier date assignment is tested on every signed dependency.
            fits = B["LAB"]["CLOCK"]["admit_times"](fixed, order)
            shift = allowed_phase(fixed, {a for x in flight for a in x}, order)
            arrival = path[-1] == v
            earlier_than_quarter = not arrival
            low = F(-1, 8) if e == 8 else F(-15, 64)
            high = F(-1, 8) if earlier_than_quarter else F(3, 8)
            assert shift == (low, high) and fits == arrival
            # Separate retrospective emitter phases; retain the very same
            # free per-link transit and forwarding wait on every preparation.
            moved = dict(fixed)
            if e % 2:
                for pair in flight:
                    for node in pair:
                        moved[node] -= F(3, 16)
            assert B["LAB"]["CLOCK"]["admit_times"](moved, order)

            if path[-1] != v:
                assert v not in path and path[-1] == 109 and forecast["door"] is None
                continue
            stop = flight[-1][1]
            observed = bisect_left(marks, stop) - launch
            assert (
                forecast["door"] == chart[str(v)]["incoming"].index(path[-2])
                and v not in path[:-1]
            )
            assert observed == forecast["elapsed"], (
                arm,
                e,
                launch,
                observed,
                forecast["elapsed"],
            )
            outcomes[arm, e] = (forecast["door"], observed)
            capture = f"{arm}/{key}"
            if launch != 7:
                continue
            s = survey["readings"][capture]
            cut = bytes.fromhex(s["book"])
            assert stop == (v, len(cut)) and (
                row["prior"][str(v)] + row["words"][str(v)]
            ).startswith(cut.hex())
            assert events[stop] == cut[-1] and sum(s["local"][str(v)][1:]) == len(cut)
            assert s["prices"] == row["closing_bids"]
            a, b = chart[str(v)]["incoming"][:2]
            assert s["members"] == [v, a, b, c]
            d, leak = P["lengths"](s, survey["roster"])
            if width == "18":
                assert not any(leak.values())
            recorded[capture] = (d, path[-2])
    # Each captured survey has been tied to one actually received ticket.
    assert set(recorded) == set(survey["readings"])
    for present, blank, drive in [
        ("occupied", "fill", "on"),
        ("vacant", "off", "drop"),
    ]:
        for n in (96, 192):
            blank_d, no = recorded[f"{blank}/8/7"]
            seen_d, yes = recorded[f"{drive}/8/7"]
            dd1 = blank_d[n]
            dd2 = seen_d[n]
            assert dd1 == dd2
            pre1 = fore[blank, 8]["distances"][n]
            pre2 = fore[drive, 8]["distances"][n]
            for metric in (dd1, dd2, pre1, pre2):
                check_tetrahedron(metric, v, no, yes, c)
            an = P["angle_sq"]
            shape = an(dd1, v, no, yes), an(dd2, v, no, yes)
            predicted = an(pre1, v, no, yes), an(pre2, v, no, yes)
            delta = an(dd2, v, yes, c) - an(dd1, v, no, c)
            initial = an(pre2, v, yes, c) - an(pre1, v, no, c)
            diffs = [abs(k - j) for k, j in zip(shape, predicted)] + [
                abs(delta - initial)
            ]
            print(
                width,
                present,
                n,
                "actual and forecast port angles",
                tuple(round(k, 4) for k in shape),
                tuple(round(k, 4) for k in predicted),
                "actual/forecast outward change",
                round(delta, 4),
                round(initial, 4),
                "worst error",
                round(max(diffs), 4),
                "6 lengths equal",
                dd1 == dd2,
            )
            # Mark each discrepancy explicitly; the 1-degree forecast is sealed.
            assert max(diffs) <= 1 and delta > 0

    return outcomes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert (
        sha256((HERE / "PREDICTION.md").read_bytes()).hexdigest()
        == "15c4145b9c4f3b7df24efa513a37c7d5da38f9566341f13ad0b7e487d4b63320"
    )
    assert (
        sha256((HERE / "preflight.json.gz").read_bytes()).hexdigest()
        == "36e2e62d68e5f5b2e8f93f0688e26f7a38c244247bf82ad6aa22a234ea6186d1"
    )
    books, sv, pre = (
        LOAD(HERE / f)
        for f in ("books.json.gz", "capture-surveys.json.gz", "preflight.json.gz")
    )
    assert books["14"]["trials"] == books["18"]["trials"]
    for w in books:
        out = score(w, books[w], sv[w], pre[w])
        print(
            "Two launch marks agree; primary capture bins and ports",
            {str(k): out[k] for k in (("off", 8), ("on", 8), ("off", 15))},
        )
