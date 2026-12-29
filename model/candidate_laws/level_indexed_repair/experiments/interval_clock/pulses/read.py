"""Audit one pulse program against its bilateral books and forecast from B alone."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parents[1] /
    "particle_identification/photon/charged_target/pulse_dates/read.py"))
A, B, T, W, H = (BASE[s] for s in ("A", "B", "T", "W", "H"))
SITES = {"A": A, "B": B, "W": W}
NEAR, IN = BASE["PHYSICAL"], BASE["INBOUND"]
D = runpy.run_path(str(HERE / "decoder.py"))
LAGS = (
    {"three": (4,), "irregular": (3, 13)},
    {"two": (8, 11), "three": (12,)},
    {"three": (8, 13), "irregular": (4,)},
)


def project(row, u):
    """Include the original arrival A -> T, before the saved continuation."""
    raw, reports = row
    events = [">"] if u == A else []
    for c in bytes.fromhex(raw.get(str(u), "")):
        door = c % 8
        if door < 3 and NEAR(u)[door] == T:
            events.append(">")
        if door >= 3 and IN(u)[door-3] == T:
            events.append("<")
    return "".join(events)


def audit(row, case, lag=(), wait=False, tagged=False):
    """Construct the committed events independently from the local rules.

    The first A -> T and its predecessors are checked at acquisition.
    Its effect here is one credit at T and a spent door at A.
    """
    name, d = case
    assert NEAR(T) == (A, W, B)
    words = defaultdict(bytearray)
    counts, dates = Counter({T: 1}), []
    bits = Counter({T: 1, W: 4, H: 2} if tagged else {})
    page = {}
    ready = {A: (NEAR(A).index(T)+1) % 3, B: NEAR(B).index(T),
             H: NEAR(H).index(B), T: d}
    # For each event, propagate only the causal information available
    # after B's twelfth contact on the T link.
    knows, links, pulses = set(), 0, [False]

    def send(u):
        nonlocal links
        side = ready[u]
        v = NEAR(u)[side]
        words[u].append(side+8*bits[u])
        words[v].append(3+IN(v).index(u)+8*bits[u])
        ready[u] = (side+1) % 3
        counts[v] += 1
        joined = bits[u] | bits[v]
        if joined == 3 and bits[v] != 3:
            page[v] = [v, counts[v]]
        bits[v] = joined
        if u in page and v not in page:
            page[v] = page[u]
        if {u, v} == {B, T}:
            links += 1
            if links == 12 and u == B:
                knows.add(B)
        if u in knows:
            knows.add(v)
        if (u, v) == (T, B) and links == 12:
            knows.add(B)
        if (u, v) == (A, T):
            pulses.append(T in knows)
        if v == W:
            dates.append(page.get(W))

    paid = 0
    before = 0
    for j, payer in enumerate(D["arrivals"](D["MENU"][name]), 1):
        if j != 1:
            if payer == "B" and before == 2 and tagged:
                send(H)
            for _ in range(3):
                send(SITES[payer])
            before += payer == "B"
        assert counts[T] == j
        while paid < j and (j == 17 or (not wait and paid+1+int(paid+1 in lag) <= j)):
            send(T)
            paid += 1
    assert paid == 17 and len(pulses) == 4
    assert row == [{str(u): w.hex() for u, w in words.items()}, dates]
    return pulses[-1]


def check():
    D["check"]()
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {"0", "1", "2", "one"}
    scores = Counter()
    for d, delays in enumerate(LAGS):
        arms = data[str(d)]
        assert set(arms) == {"flight", "local", "wait", "delay", "page"}
        assert set(arms["delay"]) == set(arms["page"]) == set(delays)
        for arm in ("flight", "local", "wait"):
            assert set(arms[arm]) == set(D["MENU"])
            for name, row in arms[arm].items():
                future = audit(row, (name, d), wait=arm == "wait")
                if arm == "wait":
                    continue
                assert row == arms["flight"][name]
                b = project(row, B)
                prediction = D["forecast"](b[:12])
                assert prediction == (name, d)
                n, hand = prediction
                for role, u in SITES.items():
                    assert D["prompt"](D["MENU"][n], hand, role) == project(row, u)
                scores["forecast"] += 1
                scores["causal"] += int(future)
        assert len({project(v, B) for v in arms["wait"].values()}) == 1
        equal = set()
        for name, deferred in delays.items():
            for kind in ("delay", "page"):
                row = arms[kind][name]
                audit(row, (name, d), lag=deferred, tagged=kind == "page")
                ab = {k: project(row, SITES[k]) for k in "AB"}
                equal.add(tuple(ab.values()))
                options = {c for c in D["CASES"] if D["compatible"](c, ab, 1)}
                assert options == {(k, d) for k in delays}
                if kind == "page":
                    author, stamp = next(p for p in row[1] if p)
                    assert author == T
                    assert {c for c in options if D["compatible"](c, ab, 1, stamp)} == {(name, d)}
                    scores["recovered"] += 1
        assert len(equal) == 1
    audit(data["one"], ("two", 0), lag=(12,))
    other = data["0"]["flight"]["three"]
    assert project(data["one"], B) == project(other, B)
    assert project(data["one"], A) != project(other, A)
    return scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
