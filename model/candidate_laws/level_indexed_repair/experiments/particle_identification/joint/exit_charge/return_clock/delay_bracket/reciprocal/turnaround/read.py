"""Audit the shared watch and construct indistinguishable propagation timings."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
load, Books = OLD["load"], OLD["Books"]


def twins(book, x, y, z, watch):
    """Two common-frame datings. Fix ALL receipt dates, the two outer
    elapsed trip times, and every event at the independent watch."""
    signatures = []
    for last_transit in (1, 3):
        time = {}
        for j, (k, data) in enumerate(book.events.items()):
            arr = 10 * j + 5
            time[k, "in"] = arr
            time[k, "out"] = arr - (last_transit if k == z else 1)
        assert all(
            time[prev] < time[key] for key in book.past for prev in book.past[key]
        )

        def trip(k1, k2):
            total = time[k2, "in"] - time[k1, "out"]
            service = time[k2, "out"] - time[k1, "in"]
            legs = time[k1, "in"] - time[k1, "out"] + time[k2, "in"] - time[k2, "out"]
            assert total == service + legs and service > 0
            return total, legs

        one, forward = trip(x, y)
        two, back = trip(y, z)
        assert forward == 2 and back == 1 + last_transit
        signatures.append(
            (
                one,
                two,
                [time[t, "in"] for t in book.events],
                [time[t, "out"] for t, data in book.events.items() if data[0] == watch],
            )
        )
    assert signatures[0] == signatures[1]


def check():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    base = load(HERE.parent.parent.parent / "books.json.gz")
    roster = data["roster"]
    assert set(data["rows"]) == set(old["rows"])
    seen = Counter()
    for key, row in sorted(data["rows"].items()):
        original = old["rows"][key]
        assert all(
            row[k] == original[k] for k in ("opening", "baseline", "admission", "cuts")
        )
        i, route, paid = key.split("/")
        i, paid = int(i), int(paid)
        a, m, t = base["ring"][i : i + 3]
        p, w = base["rim"][i + 1 : i + 3]
        assert all(row[k] == original[k] for k in ("baseline", "admission", "cuts"))
        d = roster[str(p)][0][0]
        [g] = set(roster[str(w)][0]) & set(roster[str(d)][0])
        [q] = set(roster[str(w)][0]) - {g, t}
        v = roster[str(q)][0][0]
        endpoints = {
            "dark service": (m, t),
            "forward request": (t, w),
            "watch to tip": (w, t),
            "tip to middle": (t, m),
            "first answer": (m, p),
            "reverse request": (p, d),
            "driver to relay": (d, g),
            "relay to watch": (g, w),
            "watch to relay": (w, g),
            "relay to driver": (g, d),
            "driver to pilot": (d, p),
            "second answer": (p, m),
            "completion to tip": (m, t),
            "completion to watch": (t, w),
        }
        totals = None
        endpoint_books = None
        outcomes = []
        assert set(row["cases"]) == {f"{x}/{y}/0" for x in (0, 1) for y in (0, 1)} | {
            "1/1/1",
            "1/1/2",
        }
        for label, blocks in sorted(row["cases"].items()):
            early, reverse, muted = map(int, label.split("/"))
            book = Books(roster)
            d0, x = [book.take(raw) for raw in row["opening"]]
            sci = [book.take(c["entries"]) for c in row["cuts"]]
            assert len(sci) == paid * 3 and book.events[x] == [p, m, 1, 1]
            gates = {}
            ticks = {}
            prefix = ["dark service"] if not paid else []
            expected = (
                prefix
                + ["forward request"]
                + (["first early"] if early else [])
                + ["watch to tip", "tip to middle"]
            )
            if muted != 1:
                expected += [
                    "first answer",
                    "reverse request",
                    "driver to relay",
                    "relay to watch",
                ]
                if reverse:
                    expected += ["second early"]
                expected += ["watch to relay", "relay to driver", "driver to pilot"]
                if muted != 2:
                    expected += [
                        "second answer",
                        "completion to tip",
                        "completion to watch",
                    ]
                    if not early:
                        expected += ["first late"]
                    if not reverse:
                        expected += ["second late"]
            assert [name for name, _ in blocks] == expected
            for stage, raw in blocks:
                seq = [book.take(r) for r in raw]
                if stage in endpoints:
                    u, to = endpoints[stage]
                    assert 1 <= len(seq) <= 3 and all(
                        book.events[k][0] == u for k in seq
                    )
                    assert [k for k in seq if book.events[k][1] == to] == [seq[-1]]
                    gates[stage] = seq[-1]
                else:
                    pairs = []
                    assert len(seq) == 12
                    for k in (0, 6):
                        r = seq[k : k + 6]
                        assert all(book.events[j][0] == v for j in r[:3])
                        assert all(book.events[j][0] == q for j in r[3:])
                        [admit] = [j for j in r[:3] if book.events[j][1] == q]
                        [mark] = [j for j in r[3:] if book.events[j][1] == w]
                        assert (admit, "in") in book.past[mark, "out"]
                        pairs.append(mark)
                    first, second = pairs
                    assert book.events[second][2] == book.events[first][2] + 1
                    assert book.events[second][3] == book.events[first][3] + 1
                    ticks[stage] = pairs
            if muted:
                assert "second answer" not in gates
                continue
            y, z = gates["first answer"], gates["second answer"]
            assert [x[2], y[2], z[2]] == [1, 1, 2] and book.events[z][:2] == [p, m]
            gaps = [
                book.events[y][3] - book.events[x][2],
                book.events[z][3] - book.events[y][2],
            ]
            assert gaps == [1, 1]
            whole = []
            for orient, flag, start, stop, request, reply, at in (
                ("first", early, x, y, "forward request", "watch to tip", m),
                ("second", reverse, y, z, "relay to watch", "watch to relay", p),
            ):
                req = gates[request]
                ack = gates[reply]
                marks = ticks[orient + (" early" if flag else " late")]
                order = [(start, "in"), (req, "in")]
                if flag:
                    order.extend((s, "in") for s in marks)
                order.extend([(ack, "out"), (stop, "out")])
                assert all(
                    older in book.past[newer] for older, newer in zip(order, order[1:])
                )
                if not flag:
                    assert (z, "in") in book.past[gates["completion to watch"], "in"]
                    assert all(
                        (gates["completion to watch"], "in") in book.past[k, "in"]
                        for k in marks
                    )
                assert book.events[start][1] == at == book.events[stop][0]
                assert book.events[req][1] == w == book.events[ack][0]
                whole.append(book.events[ack][2] - book.events[req][3])
            assert whole == [2 * early, 2 * reverse]
            signature = Counter({(k[0], k[1]): k[2] for k in book.events})
            if totals is None:
                totals = signature
            assert totals == signature
            # Each observer sees one uninterrupted local tape with no
            # experimenter stage labels. Decode the switches from W alone.
            record = [
                *row["opening"],
                *[c["entries"] for c in row["cuts"]],
                *[entry for _, block in blocks for entry in block],
            ]

            def tape(u):
                return [int(entry[str(u)], 16) for entry in record if str(u) in entry]

            visible = (tape(m), tape(p))
            if endpoint_books is None:
                endpoint_books = visible
            assert visible == endpoint_books
            local = tape(w)
            turn1 = local.index(roster[str(w)][0].index(t))
            turn2 = local.index(roster[str(w)][0].index(g), turn1 + 1)
            donor = 3 + roster[str(w)][1].index(q)
            decoded = (
                local[:turn1].count(donor),
                local[turn1 + 1 : turn2].count(donor),
            )
            assert decoded == (2 * early, 2 * reverse)
            seen[tuple(gaps), decoded] += 1
            twins(book, x, y, z, w)
            outcomes.append((early, reverse, gaps, whole))
        if i == 0:
            print(
                key,
                "(forward early, reverse early, trip gaps, complete watch intervals)",
                outcomes,
            )
    print(
        "Matched terminal door traffic across all crossed timings; two positive-time transit models on all 32 answering arms."
    )
    return seen


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    OLD["check"]()
    check()
