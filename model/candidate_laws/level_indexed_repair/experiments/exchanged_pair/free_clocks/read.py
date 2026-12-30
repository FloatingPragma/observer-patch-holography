"""Compare possible periods using matched issues, receipts and each receiver's book."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TICKETS = run_path(str(HERE.parents[2] / "observer_trials" / "tickets.py"))
clock_interval = run_path(str(HERE / "causal.py"))["clock_interval"]
WIDE = {72: {45: "A", 65: "B", 79: "B"}, 12: {49: "A", 15: "A", 3: "B"}}
NARROW = {72: {45: "A", 65: "B"}, 12: {49: "A", 3: "B"}}


def reconstruct(archive, name):
    sources = list(map(int, name.split("/")))
    trial = archive["trials"][name]
    survey = archive["survey"]
    assert trial["funds"] == [
        [u, survey[str(u)]["credit"] + survey[str(u)]["debit"], [1]]
        for u in sorted(sources)
    ]
    case = {
        "grants": sources,
        "local": {
            u: dict(b, words=trial["books"].get(u, "")) for u, b in survey.items()
        },
    }
    ledger, receipts = TICKETS["books"](case, archive["sink"])
    edges = []
    for u, book in ledger.items():
        for i, event in enumerate(book):
            if i:
                edges.append(((u, i - 1), (u, i)))
            if event["op"] < 3 and event["peer"] != archive["sink"]:
                v, j, _ = receipts[event["ticket"]]
                edges.append(((u, i), (v, j)))
    origins, ends = {}, []
    for label, u in zip("AB", sources):
        flight = TICKETS["follow"](case, archive["sink"], u)
        for hop in flight["route"]:
            receipt = hop["receipt"]
            if receipt:
                v, j, _ = receipts[receipt["ticket"]]
                assert (v, j) not in origins
                origins[v, j] = label
        ends.append(flight["end"])
    return ledger, edges, origins, ends


def aperture(ledger, origins, doors):
    groups, words, truth = {}, {}, {}
    for u, door in doors.items():
        groups[u, "A"], groups[u, "B"] = [], []
        labels, traced = [], []
        for i, e in enumerate(ledger[u]):
            if e["op"] >= 3 and e["peer"] in door:
                label = door[e["peer"]]
                labels.append(label)
                traced.append(origins.get((u, i), "?"))
                groups[u, label].append((u, i))
        words[u], truth[u] = "".join(labels), "".join(traced)
    return groups, words, truth


def local_interval(word):
    # d + i*r is date A_i, and j is date B_j. Keep strict bounds on d.
    lower, upper = [], []
    i = j = -1
    for n, label in enumerate(word):
        if label == "A":
            i += 1
        else:
            assert label == "B"
            j += 1
        if n and word[n - 1] != label:
            (lower if label == "A" else upper).append((i, j))
    lo, hi = Fraction(0), None
    for i, j in lower:
        for k, ell in upper:
            if k > i:
                new = Fraction(ell - j, k - i)
                hi = new if hi is None else min(hi, new)
            elif k < i:
                lo = max(lo, Fraction(ell - j, k - i))
            elif j >= ell:
                return None
    return (lo, hi) if hi is None or lo < hi else None


def describe(archive):
    results = {}
    for name in archive["trials"]:
        ledger, edges, origins, ends = reconstruct(archive, name)
        detectors = {"wide": WIDE, "narrow": NARROW}
        if name == "0/32":
            control = {
                u: {
                    ledger[u][i]["peer"]: label
                    for (v, i), label in origins.items()
                    if v == u
                }
                for u in (10, 39)
            }
            detectors["control"] = control
        results[name] = {"ends": ends}
        for tag, doors in detectors.items():
            groups, words, truth = aperture(ledger, origins, doors)
            intervals = {u: local_interval(s) for u, s in words.items()}
            feasible = clock_interval(edges, groups)
            results[name][tag] = dict(
                words=words, truth=truth, intervals=intervals, joint=feasible
            )
    return results


def verify(archive):
    rows = describe(archive)
    assert set(rows) == {
        "0",
        "2",
        "32",
        "63",
        "65",
        "70",
        "0/32",
        "2/65",
        "2/70",
        "63/65",
        "63/70",
    }
    F = Fraction
    for pair in ("63/65", "2/70", "2/65", "63/70"):
        row = rows[pair]
        assert row["ends"] == ["collection", "collection"]
        w, n = row["wide"], row["narrow"]
        assert w["truth"] == w["words"] == {72: "ABBABBABBABBA", 12: "BAABAABAA"}
        assert w["intervals"] == {72: (F(7, 4), F(5, 2)), 12: (F(1, 3), F(2, 3))}
        assert w["joint"] is None
        assert n["truth"] == n["words"] == {72: "ABABABABA", 12: "BABABA"}
        assert n["joint"] == (F(3, 4), F(3, 2))
        assert n["intervals"][72] == n["joint"] and n["intervals"][12] == (
            F(1, 2),
            F(2),
        )
    ctrl = rows["0/32"]["control"]
    assert ctrl["truth"] == ctrl["words"] == {10: "BABBABBBABB", 39: "BAABAABAAB"}
    assert ctrl["intervals"] == {10: (F(2), F(3)), 39: (F(1, 3), F(3, 5))}
    assert ctrl["joint"] is None
    n = rows["0/32"]["narrow"]
    assert n["truth"] == {72: "B" * 9, 12: "B" * 8}
    assert n["joint"] == (F(5, 6), F(6, 5))
    for source in ("2", "63", "65", "70", "0", "32"):
        assert rows[source]["ends"] == ["collection"]
        single = rows[source]["narrow"]
        assert all(set(w) == {"A", "B"} for w in single["words"].values())
        assert all(set(w) == {"A"} for w in single["truth"].values())
        lo, hi = single["joint"]
        assert lo < 1 < hi
    print(
        "Four two-source releases: raw periods incompatible; fixed inlets admit exactly 3/4 < A/B < 3/2."
    )
    print(
        "All six single sources trigger both inlet labels. Both crossed launches retain independently traced origins."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the evidence checks.")
    verify(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
