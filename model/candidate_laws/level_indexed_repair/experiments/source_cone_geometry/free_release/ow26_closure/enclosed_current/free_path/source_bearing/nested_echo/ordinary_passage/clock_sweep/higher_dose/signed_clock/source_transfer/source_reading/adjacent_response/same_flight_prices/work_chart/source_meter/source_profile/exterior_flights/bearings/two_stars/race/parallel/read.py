"""Observer 35's enabled issue versus a returning payment. Standard library only."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = run_path(str(HERE.parent / "reserve_clock/optical.py"))
R = LAW["R"]
A, B, C = R["A"], R["B"], R["CONTROL"]
PRICE = run_path(str(HERE / "chart.py"))["forecast"]
ISSUE = run_path(str(HERE.parent / "last_issue.py"))["issued"]
DIGEST = "250cbcce99c54dcfa71853e34e357c3ae58b6c0b79e92de52597b5b48ea1d25c"


def decode(word, doors):
    return [(-1 if x < 3 else 1) * doors[x >= 3][x % 3] for x in bytes.fromhex(word)]


def panel(label, swap, opening, record):
    _, base, sink, stock, hand, _ = opening
    roster = base.copy()
    if swap:
        u, i = (35, 0) if swap == 1 else (18, 1)
        priority = base[u][1].copy()
        priority[i], priority[i + 1] = priority[i + 1], priority[i]
        roster[u] = [base[u][0], priority]
    prefix, contacts, rows, _ = record
    assert all(roster[int(k)] == v for k, v in contacts.items())
    direct = label == B
    counts = Counter()
    for mode, (w, data, grants) in rows.items():
        from52 = mode.startswith("52")
        plan = mode.removeprefix("52")
        first = [52, 68, [1]] if from52 else [35, 72, [1]]
        expected = [first]
        if plan != "solo":
            expected.append(
                [35, 74 + from52 + (plan == "late"), [3 if plan == "burst" else 1]]
            )
        assert grants == sorted(expected)
        written = R["C"]["joined"](prefix, [w])
        reports = R["reports"](written, roster, sink, {0, 18, 35, 52, 56})
        keys = [(u, v) for u in (0, 18, 52, 56) for v in (u, 35)]
        assert set(data) == {f"{u}/{v}" for u, v in keys}
        for u, v in keys:
            peer = 35 if v == u else u
            assert data[f"{u}/{v}"] == reports[f"{v}/{peer}"]
        counts["settings"] += 1
        counts["marks"] += sum(map(len, data.values()))
        counts["receipts"] += sum(x >= 3 for v in w.values() for x in bytes.fromhex(v))
        # Predict the whole continuation from the earlier paid survey.
        for f in (1, 5, 9):
            result, pay, take = PRICE(roster, sink, stock, hand, mode, D=10, flight=f)
            assert result == w
            if mode == "52late":
                assert take[35][1] - take[35][0] == 140
                assert take[35][2] - take[35][1] == (20 if direct else 80)
                assert pay[35][2] - pay[35][1] == 20
            if mode == "burst" and not direct:
                assert take[18][1] == take[18][2] == pay[35][1] + 20 + f

        at35 = decode(w["35"], roster[35])
        at18 = decode(w["18"], roster[18])
        if from52:
            assert at35[:4] == [52, -56, 56, -18]
            assert data["18/18"][55] == 38
            assert at18[:2] == [35, -(35 if direct else 9)]
        if plan == "twin":
            # Follow the two specifically addressed replies, allowing intervening issues.
            assert at35[2 + from52 : 4 + from52] == [-18, -52]
            answers = [v for v in at35[4 + from52 :] if v > 0]
            tie = direct != from52
            assert answers[:2] == (
                [18, 52] if (not swap if tie else direct) else [52, 18]
            )
        if plan == "late":
            assert at35[3 + from52] == (18 if direct else -52)
        if plan == "burst":
            assert at35[:5] == [-56, 56, -18, -52, -56]
            if direct:
                assert at18[:3] == [35, -35, 35]
            else:
                assert at18[:4] == [35, -9] + ([35, 9] if swap else [9, 35])
                assert decode(w["9"], roster[9])[:2] == [18, -18]
                # Changing recovery alone separates these arrivals.
                early = PRICE(roster, sink, stock, hand, mode, 10, 5, 19)[0]
                late = PRICE(roster, sink, stock, hand, mode, 10, 5, 21)[0]
                assert decode(early["18"], roster[18])[2:4] == [35, 9]
                assert decode(late["18"], roster[18])[2:4] == [9, 35]
    return counts


def comparison(frames):
    marks, books = {}, {}
    for label, (prefix, roster, sink, cases, _) in frames.items():
        record = ARCH[label + "/0"]
        assert record[0] == prefix
        rows = record[2]
        assert rows["52solo"][0] == cases[52]["books"]
        w, registered, _ = rows["52late"]
        full = R["C"]["joined"](prefix, [w])
        peers = set(full) - {35}
        assert len(peers) == 162
        out, paid = ISSUE(full, roster, sink, peers)
        assert paid[35, 39] == (18, 57) and paid[18, 56 if label == B else 54] == (
            35,
            38,
        )
        assert full[35][:76].count(2) == 13 and full[18][:113].count(1) == 19
        for u in (0, 18, 52, 56):
            assert [out[35, k][u][1] for k in range(1, 40)] == registered[f"{u}/35"][
                :39
            ]
        assert registered["56/35"][36:39] == [21, 24, 24]
        assert registered["18/35"][36:39] == [53, 53, 56]
        assert registered["0/35"][36:39] == [142, 142, 148 if label == B else 145]
        marks[label] = [out[35, k] for k in range(1, 40)]
        books[label] = full
    assert marks[C][:38] == marks[B][:38]
    assert {
        u
        for u in marks[B][37]
        if any(x[u] != y[u] for x, y in zip(marks[A][:38], marks[B][:38]))
    } == {12, 25}
    assert books[C][35][:76] == books[B][35][:76]
    assert list(books[C][35][76:78]) == [0, 3] and list(books[B][35][76:78]) == [3, 0]
    # A reported issue and the credit attached to it give the length of the visible prefix.
    ends = {u: sum(v) for u, v in marks[C][37].items() if sum(v)}
    assert len(ends) == 117 and ends[12] == 287
    assert all(books[C][u][:k] == books[B][u][:k] for u, k in ends.items())
    assert [12, 284, [1]] in ARCH[B + "/0"][3] and not any(
        u == 12 for u, _, _ in ARCH[C + "/0"][3]
    )
    for column in (0, 1):
        diff = [v[column] - marks[C][38][u][column] for u, v in marks[B][38].items()]
        assert min(diff) == 0 and sum(d > 0 for d in diff) == 55
    print(
        "35 before issue 39: 162 peer histories agree through receipt 38. B dominates C at 39 on both counts."
    )


def outside(opening):
    _, roster, sink, stock, hand, _ = opening
    load = R["Z"]["load"]
    old = load(
        "rotation/launches.json.gz",
        "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534",
    )[C][3]
    archive = load(
        "parallel/outside.json.gz",
        "fe220d0ec344c3b79f2312a407eb15d24747a93b2107c88bd01b81c6ecdc6aba",
    )
    prefix = ARCH[C + "/0"][0]
    # The directed order fixes each complete preliminary journey.
    histories = {}
    earlier = {}
    bounds = {
        90: (25, 21, 53, 207),
        46: (172, 152, 88, 274),
        69: (90, 74, 64, 311),
        96: (81, 61, 12, 274),
    }
    assert set(map(int, archive)) == bounds.keys()
    for site in bounds:
        key = str(site)
        cut, approach, (w, data, grants) = archive[key]
        assert cut == len(bytes.fromhex(prefix[key]))
        assert approach == old[key][0] and "35" not in approach and "52" not in approach
        route, _ = R["F"]["R"]["route"](site, approach, roster, sink)
        assert grants == [[35, 76, [1]], [52, 68, [1]]]
        # The fresh purchase ends at a vacancy. Each issue advances the local door.
        s, h = stock.copy(), hand.copy()
        assert s[route[-1]] == 0
        s[route[-1]] = 1
        for u, v in zip(route, route[1:]):
            assert s[u] == 1 and roster[u][0][h[u]] == v
            h[u] = (h[u] + 1) % 3
        assert PRICE(roster, sink, s, h, "52late")[0] == w
        full = R["C"]["joined"](prefix, [approach, w])
        reconstructed = R["reports"](full, roster, sink, {0, 18, 35, 52, 56})
        for u in (0, 18, 52, 56):
            assert data[f"{u}/35"] == reconstructed[f"35/{u}"]
            assert data[f"{u}/{u}"] == reconstructed[f"{u}/35"]
        out, paid = ISSUE(full, roster, sink, set(full) - {35})
        assert paid[35, 39] == (18, 57)
        assert paid[18, 54 if site == 96 else 56] == (35, 38)
        # At issue 38 only a sender's prefix ending at its latest carried issue is visible.
        ends = {u: sum(v) for u, v in out[35, 38].items() if sum(v)}
        assert (cut, ends[site], len(route) - 1, route[-1]) == bounds[site]
        assert ends[site] < cut
        ends[35] = 76
        earlier[site] = {u: bytes(full[u][:k]) for u, k in ends.items()}
        assert len(earlier[site]) == 118
        histories[site] = [out[35, k] for k in range(1, 40)]
        assert list(full[35][76:78]) == ([0, 3] if site == 96 else [3, 0])
        assert data["0/35"][36:39] == [142, 142, 145 if site == 96 else 148]
        assert data["18/35"][36:39] == [53, 53, 56] and data["56/35"][36:39] == [
            21,
            24,
            24,
        ]
    for u, larger in ((90, 62), (46, 57), (69, 61)):
        assert earlier[u] == earlier[96]
        peers = set(histories[u][0]) | set(histories[96][0])
        assert all(
            a.get(k, (0, 0)) == b.get(k, (0, 0))
            for a, b in zip(histories[u][:38], histories[96][:38], strict=True)
            for k in peers
        )
        for col in (0, 1):
            diff = [
                histories[u][-1].get(k, (0, 0))[col]
                - histories[96][-1].get(k, (0, 0))[col]
                for k in peers
            ]
            assert min(diff) == 0 and sum(d > 0 for d in diff) == larger
        print(
            f"{u} vs 96: 118 identical funded prefixes, {larger} larger counts out of {len(peers)} on each coordinate."
        )


def check():
    frames = {label: (p, r, s, c, paths) for label, p, r, s, c, paths in R["load"]()}
    counts = Counter()
    for opening in LAW["openings"]():
        label = opening[0]
        if label == C:
            outside(opening)
        for i in range(3):
            counts.update(panel(label, i, opening, ARCH[label + "/" + str(i)]))
        w, r = ARCH[label + "/0"][:2]
        v, q = ARCH[label + "/1"][:2]
        before, after = decode(w["35"], r["35"]), decode(v["35"], q["35"])
        assert [
            k for k, (x, y) in enumerate(zip(before, after, strict=True)) if x != y
        ] == [42, 43]
    assert counts["settings"] == 45
    comparison(frames)
    print(dict(counts))


ARCH = R["Z"]["load"]("parallel/echoes.json.gz", DIGEST)
if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
