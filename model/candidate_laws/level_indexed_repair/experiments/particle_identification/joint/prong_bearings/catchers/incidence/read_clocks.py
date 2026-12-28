"""Check both sides of each transfer and reconstruct the pages without the kernel."""

from collections import Counter, defaultdict, deque
from itertools import permutations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "read.py"))
book, read_books = prior["book"], prior["read_books"]
U, W, A, F, B, P, L, J, R, K = (prior[k] for k in ("U", "W", "A", "F", "B", "P", "L", "J", "R", "K"))
V, D, Q = 32676988, 32676880, 32676874
H, NEXT, X = 32674318, 32674315, 32674313
BITS = (1, 2, 4, 8, 16)
TRIPLES = set(permutations(BITS, 3))
PARK = prior["prior"]["prior"]["PARK"]


def retained(local, labels, reverse=False):
    """Match nth debit to nth credit. Only read an original available at issue."""
    masks = Counter(labels)
    written = defaultdict(dict)
    credits = Counter()
    mail = defaultdict(deque)
    todo = {h: deque(events) for h, events in local.items()}
    while todo:
        progress = False
        for h in sorted(todo, reverse=reverse):
            direction, peer, tag = todo[h][0]
            if direction == "out":
                assert masks[h] == tag
                mail[h, peer].append((tag, written[h].copy()))
            else:
                if not mail[peer, h]:
                    continue
                actual, copies = mail[peer, h].popleft()
                assert actual == tag
                credits[h] += 1
                joined = masks[h] | tag
                if joined != masks[h] and joined.bit_count() == 2:
                    assert joined not in written[h]
                    written[h][joined] = h, credits[h]
                masks[h] = joined
                for pair, stamp in copies.items():
                    written[h].setdefault(pair, stamp)
            todo[h].popleft()
            if not todo[h]:
                del todo[h]
            progress = True
        assert progress, "Unmatched or cyclic journal dependencies"
    assert not any(mail.values())
    return {str(h): sorted([bits, writer, stamp] for bits, (writer, stamp) in copies.items())
            for h, copies in written.items() if copies}


def verify(row, roster, labels, residents, grants):
    local, _ = read_books(row["words"], roster)
    actual = {k: sorted(pages) for k, pages in row.get("pages", {}).items()}
    assert actual == retained(local, labels) == retained(local, labels, True)
    stock = Counter(residents) + Counter(grants)
    for h, events in local.items():
        exits = []
        for direction, peer, _ in events:
            if direction == "in":
                stock[h] += 1
            else:
                assert stock[h] > 1
                stock[h] -= 1
                exits.append(roster[str(h)][0].index(peer))
        assert all(y == (x + 1) % 3 for x, y in zip(exits, exits[1:]))
    assert set(stock.values()) <= {0, 1}
    return local


def forecast(pages):
    """Only the observer's retained originals enter the three-label forecast."""
    dates = [stamp for _, writer, stamp in pages if writer == W]
    assert len(dates) <= 1
    second = any(writer == D and stamp == 1 for _, writer, stamp in pages)
    return (dates[0] if dates else None), 1 + int(second)


def clock(events, peer):
    """Number of credits preceding a named issue on a single local book."""
    i, = [i for i, ev in enumerate(events) if ev[:2] == ("out", peer)]
    return sum(ev[0] == "in" for ev in events[:i])


def compare(rows):
    for priority, panel in enumerate(rows):
        assert priority == panel["priority"]
        yield priority, panel["roster"], panel["runs"]
    assert len(rows) == 2


def order_check():
    orders = book(HERE / "order.json.gz")
    for priority, roster, runs in compare(orders):
        assert len(runs) == 24
        for x, y, arm in product((J, L), (J, R), ("original", "plain", "marked")):
            pair = [runs[f"{x}/{y}/{arm}/{e}"] for e in (0, 1)]
            grants = [F] * 8 + [F if arm == "original" else V] + PARK[:4]
            tag = int(arm == "marked")
            for early, run in enumerate(pair):
                assert run["grants"] == grants
                loc = verify(run, roster, {V: tag}, [F, W, P, A, B], grants)
                assert [clock(loc[U], h) for h in (F, W, P)] == [3, 4 - early, 4]
                assert loc[W][0] == ("in", U, tag * (1 - early))
                assert loc[P][0] == ("in", U, tag)
                assert loc.get(K, []) == ([("in", J, tag)] if x == y == J else [])
                assert set(map(int, run["probes"])) == {F, U, W, P, A, B, J, K, L, R, V}
                for site, test in run["probes"].items():
                    assert test["free"] == 0 and test["cost"] in (1, 2)
                    _, sends = read_books(test["words"], roster)
                    assert [int(site)] == [h for h, _, _ in sends.elements()]
            a, b = pair
            keys = a["words"].keys() | b["words"].keys()
            changed = {int(k) for k in keys if a["words"].get(k) != b["words"].get(k)}
            assert changed == ({U, W, A, x} if tag else {U})
            if not tag:
                assert a["probes"] == b["probes"]
            assert a["probes"][str(K)] == b["probes"][str(K)]

    for priority, roster, runs in compare(book(HERE / "pages.json.gz")):
        assert orders[priority]["roster"] == roster
        settings = TRIPLES | set(product((0, 1), (0, 2), (0, 4)))
        for run in runs:
            labels = run["labels"]
            settings.remove(tuple(labels))
            assert len(run["pair"]) == 2
            seen = []
            for early, record in enumerate(run["pair"]):
                loc = verify(record, roster, dict(zip((V, W, A), labels, strict=True)),
                             [F, W, P, A, B], [F] * 8 + [V] + PARK[:4])
                assert loc[K] == [("in", J, sum(labels))]
                pages = record["pages"].get(str(K), [])
                seen.append(pages)
                assert clock(loc[U], W) == 4 - early
                if all(labels):
                    assert (forecast(pages)[0] == 1) == (clock(loc[U], W) == 4)
                    expected = (A if priority else J) if early else W
                    assert [author for _, author, _ in pages] == [expected]
                elif sum(labels) == 1:
                    assert record["words"] == orders[priority]["runs"][f"{J}/{J}/marked/{early}"]["words"]
            assert (seen[0] != seen[1]) == all(labels)
        assert not settings


def dates_check():
    counts = Counter()
    residents = {32676982, F, U, H, X, D, 32674310, 32674307, 32674328, L, A, B, P}
    for _, roster, runs in compare(book(HERE / "dates.json.gz")):
        setups = set(product((U, D), TRIPLES | {(1, 2, 0)}, (U, 32676982),
                             (D, H), (32674310, L)))
        for run in runs:
            source, bits = run["source"], run["labels"]
            u, d, side, p = run["grants"]
            setups.remove((source, tuple(bits), u, d, side))
            assert p == P
            actual = verify(run, roster, dict(zip((source, W, A), bits, strict=True)),
                            residents, run["grants"])
            stamp = 1 + (actual[W][0][1] != source)
            assert actual[W][stamp - 1] == ("in", source, bits[0])
            assert run["pages"][str(W)] == [[sum(bits[:2]), W, stamp]]
            for site, sender in ((K, J), (Q, P)):
                # Both receipts are maximal events, with no possible relay between them.
                assert len(actual[site]) == 1 and actual[site][0][:2] == ("in", sender)
                copies = run["pages"].get(str(site), [])
                reading = forecast(copies)[0]
                caught = site == Q or side != L or (u == U and d == D)
                assert actual[site][0][2] == (sum(bits) if caught else bits[2])
                if not bits[2]:
                    assert copies == ([[sum(bits), site, 1]] if caught else [])
                else:
                    assert reading == (stamp if caught else None)
                    counts[site, side == L, reading is not None] += 1
        assert not setups
    assert counts == {(Q, True, True): 960, (K, True, True): 240, (K, True, False): 720,
                      (Q, False, True): 960, (K, False, True): 960}


def interval_check():
    references = {}
    counts = Counter()
    for case in ("intervals", "markers", "duplex"):
        duplex = case == "duplex"
        residents = [U, D, A, B, P, L, H, NEXT] + ([] if duplex else [32674328])
        choices = {(None, (1, 2, 4))}
        if case == "markers":
            choices = {(X, m) for m in permutations(BITS, 4)}
            choices.update((h, (1, 2, 4, 8)) for h in (L, P))
        if duplex:
            choices = {(None, m) for m in TRIPLES}
        for priority, roster, runs in compare(book(HERE / (case + ".json.gz"))):
            setups = set(product((U, D), choices, (H, NEXT)))
            comparisons = defaultdict(dict)
            for run in runs:
                source, marker = run["source"], run.get("marker")
                bits = tuple(run.get("labels", (1, 2, 4)))
                grants = run["grants"]
                inlet = grants[-1]
                setups.remove((source, (marker, bits), inlet))
                assert grants == [U, P, H if duplex else 32674328, D, D, D, inlet]
                sites = [source, W, H if duplex else A] + ([marker] if marker else [])
                local = verify(run, roster, dict(zip(sites, bits, strict=True)), residents, grants)
                stamps = run["pages"]
                remote = stamps[str(Q)]
                date, gap = forecast(remote)
                assert date == 1 + (source != local[W][0][1])
                assert [sum(bits[:2]), W, date] in remote
                assert len(local[K]) == len(local[Q]) == 1
                assert local[K][0][:2] == ("in", J) and local[Q][0][:2] == ("in", P)
                elapsed = clock(local[W], U) - clock(local[W], A)
                assert elapsed == 1 + (inlet == H)
                key = priority, source, inlet
                contacts = {h: [e[:2] for e in events] for h, events in local.items()}
                if case == "intervals":
                    references[key] = contacts
                if case == "markers":
                    assert references[key] == contacts
                    flag, observed = [int(bool(local[h][0][2] & bits[-1])) for h in (K, Q)]
                    if marker == X:
                        assert (flag, 1 + observed) == (0, elapsed)
                        counts["marker"] += 1
                    else:
                        assert flag == observed == 1
                    continue
                assert local[K][0][2] == local[Q][0][2] == sum(bits)
                comparisons[source, bits][elapsed] = local, stamps
                if duplex:
                    expected = [sum(bits[:2]), A, 1] if priority else [sum(bits[:2]), W, date]
                    assert stamps[str(K)] == [expected]
                    if source == D:
                        assert gap == elapsed
                        if elapsed == 2:
                            assert [bits[0] + bits[2], D, 1] in remote
                        counts["duplex"] += 1
                    else:
                        assert gap == 1
                        counts["miss"] += int(gap != elapsed)
                else:
                    assert stamps[str(K)] == remote == [[3, W, date]]
                    assert clock(local[W], A) == 2
                    assert clock(local[W], U) % 2 == 2 - elapsed
            assert not setups
            for (source, _), pair in comparisons.items():
                (first, pages1), (second, pages2) = pair[1], pair[2]
                for h in (A, J, K, U, P, Q):
                    assert first[h] == second[h]
                assert pages1[str(K)] == pages2[str(K)]
                assert (pages1[str(Q)] != pages2[str(Q)]) == (duplex and source == D)
                if not duplex:
                    assert pages1 == pages2
    assert counts == {"marker": 960, "duplex": 240, "miss": 120}


def main():
    order_check()
    dates_check()
    interval_check()
    print("Both readers matched W on 960 long paths. Q read both gaps on 240 three-label trials.")
    print("On the switched inlet Q missed 120 of 240. The other reader kept A's page under native priority.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
