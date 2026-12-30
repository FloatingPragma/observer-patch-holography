"""Check all paid edges, forecast the released bond and its four face changes."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
GRID = run_path(str(HERE.parents[2] / "energy/rest_pair/optical_x/incident_burst/levels.py"))
peers = cache(GRID["peers"])
LABS = {2004: (2027, 2007, 2000), 1988: (1827, 1991, 1986)}


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def read_pages(pages):
    paid, received = Counter(), Counter()
    for name, raw in pages.items():
        u = int(name)
        for w in bytes.fromhex(raw):
            assert 0 <= w < 6
            if w < 3:
                paid[u, peers(u)[w]] += 1
            else:
                received[sorted(peers(u))[w - 3], u] += 1
    assert paid == received
    return paid


def price_reports(faces, jobs):
    assert {int(u) for u in jobs} == {u for face in faces for u in face}
    hands, price = {}, {}
    for station, (n, pages) in jobs.items():
        u = int(station)
        payments = read_pages(pages)
        assert n in (0, 1, 2) and payments.total() == 1
        (payer, v), = payments
        assert payer == u
        price[u], hands[u] = n, peers(u).index(v)
    values = []
    for f in faces:
        assert len(f) == len(set(f)) == 6
        total = 0
        for j, u in enumerate(f):
            incoming, out = peers(u).index(f[j-1]), peers(u).index(f[(j+1) % len(f)])
            assert (out - incoming) % 3 == 1
            total += int(incoming < hands[u]) - int(out < hands[u])
        values.append(total)
    return hands, price, tuple(values)


def curl(f, paid):
    return sum(paid[u, v] - paid[v, u] for u, v in zip(f, f[1:] + f[:1]))


def follow(pages, first):
    """Recover a one-surplus flight by tracing its unique mobile sender."""
    edges = read_pages(pages)
    route = [first]
    payout = {int(u): [v for v in bytes.fromhex(raw) if v < 3] for u, raw in pages.items()}
    while edges.total():
        u = route[-1]
        v = peers(u)[payout[u].pop(0)]
        assert edges[u, v] > 0
        edges[u, v] -= 1
        route.append(v)
    return route


def outcome(g, sense, turned, live, r, original):
    off, w, motor = LABS[g]
    faces = r["faces"]
    assert len({tuple(f) for f in faces}) == 4
    setup = read_pages(r["commission"])
    assert setup == (Counter({(g, off): 1, (off, g): 1}) if turned else Counter())
    assert all(curl(f, setup) == 0 for f in faces)
    hands, cold_price, cold = price_reports(faces, r["cold_jobs"])
    assert cold_price[g] == cold_price[off] == 1
    assert peers(g)[hands[g]] == (w if turned else off)
    assert r["fund_motor"] == 42
    clock, stamp = 0, None
    path, cuts, frontier = [], {}, []
    prefix = Counter()
    for pages, retired, launch, marker in r["steps"]:
        edges = read_pages(pages)
        motor_payments = Counter({(u, v): n for (u, v), n in edges.items() if u == motor})
        if motor_payments:
            assert motor_payments == Counter((motor, v) for v in peers(motor))
        assert sorted(retired) == sorted(v for u, v in motor_payments)
        assert all(curl(f, motor_payments) == 0 for f in faces)
        for code in bytes.fromhex(pages.get(str(w), "")):
            if code >= 3:
                payer = sorted(peers(w))[code - 3]
                if payer == motor:
                    clock += 1
                elif payer == g:
                    assert stamp is None
                    stamp = clock
        science = edges - motor_payments
        assert science.total() <= 1
        if launch:
            assert live and not path and clock == 1 and not science
            path = [1940]
        if science:
            (u, v), = science
            assert path[-1] == u
            path.append(v)
        if "incident" not in cuts:
            frontier.append((pages, launch, marker))
        prefix.update(edges)
        if marker:
            assert live and marker not in cuts
            hands_at, prices, field = price_reports(faces, r["jobs"][marker])
            assert field == tuple(n - curl(f, prefix) for n, f in zip(cold, faces))
            cuts[marker] = (hands_at, prices, field)
            if marker == "incident":
                assert path[-1] == g and path.count(g) == 1
                assert prices[g] == 0 and hands_at[g] == hands[g]
                assert prices == {**cold_price, g: 0, motor: 0}
            elif marker == "outgoing":
                assert path[-2] == g and path[-1] == peers(g)[hands[g]]
                delta = tuple(a-b for a,b in zip(field, cuts["incident"][2]))
                prediction = tuple(-curl(f, Counter({(g, peers(g)[hands[g]]): 1})) for f in faces)
                assert delta == prediction and sorted(delta) == [-1, 0, 0, 1]
            else:
                raise AssertionError(marker)
    assert clock == 13 and not any(motor in edge for edge in zip(path, path[1:]))
    if not live:
        assert not path and stamp is None and not cuts
        return None
    control = follow(original, 1940)
    i = control.index(g)
    assert control[i + 1] == w and off not in control
    assert path == (control if turned else control[:i + 1] + [off, g] + control[i + 1:])
    assert path[-1] == 160 and len(cuts) == 2 and stamp is not None
    return dict(cold=cold, field=cuts["incident"][2], prices=cuts["incident"][1],
                predicted=peers(g)[cuts["incident"][0][g]], arrival=stamp,
                after=cuts["outgoing"][2], prefix=frontier, faces=faces)


def check():
    books = load(HERE / "books.json.gz")
    original = load(HERE.parents[1] / "angular_aperture/work/books.json.gz")
    results = {}
    for g in LABS:
        for sense in (-1, 1):
            outputs = []
            for turned in (0, 1):
                flight = original["cases"][f"flight/2/{sense}/2/0"]["capture"]
                for live in (0, 1):
                    row = books[f"{g}/{sense}/{turned}/{live}"]
                    reading = outcome(g, sense, turned, live, row, flight)
                    if live:
                        outputs.append(reading)
            bypass, direct = outputs
            for name in ("faces", "cold", "field", "prices", "prefix"):
                assert bypass[name] == direct[name]
            assert direct["arrival"] + 1 == bypass["arrival"]
            assert max(abs(a-b) for a,b in zip(bypass["after"], direct["after"])) == 2
            results[g, sense] = outputs
    assert len(books) == 16
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results = check()
    for k, (b, d) in results.items():
        print(k, "incident", d["field"], "next fields", d["after"], b["after"],
              "direct/detour local arrival", d["arrival"], b["arrival"])

    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "optical-reciprocal-turn" and deck["rows"] == ["OW-29"]
    assert all((HERE / f["evidence"]).is_file() for f in deck["frames"])
    values = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    bypass, direct = results[1988, 1]
    displayed = ", ".join(str(v) for v in direct["field"]).replace("-", "−")
    assert values[0] == ["2", displayed, str(direct["prices"][1988])]
    a, b = direct["after"][0], bypass["after"][0]
    assert values[1] == [str(a), str(b), str(abs(a-b)//2)]
    dates = [f"{d['arrival']} / {b['arrival']}" for b, d in (results[1988, s] for s in (1, -1))]
    assert values[2] == dates + ["13"]
