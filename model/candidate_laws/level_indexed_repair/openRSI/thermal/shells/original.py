"""Replay both tagged-delivery tests from signed issue and receipt books."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "job_count.py"))
G = J["EXP"]
R = run_path(str(HERE / "acquire_original.py"))
GRAPH = run_path(str(HERE / "price.py"))["graph"]
DIGEST = "56484298fe05918e141d851336da93f27bf3839623130ecdfd18d5ae00311925"
REPEAT = "944ef12b3c4743a7451b48edf79a8ff4bf401fa1fbaca39e25202fb34201df53"
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
TARGET = (6 << 32) + 2923 + 1
DELIVERED = [0] * 8 + [TARGET, (47 << 32) + 1251 + 1]


def plain(rows):
    return {u: bytes(k % 8 for k in bytes.fromhex(w)) for u, w in rows}


def replay(state, rows, contacts):
    """One cut. Recover page ownership using directed ordinals and local order."""
    books = {u: bytes.fromhex(w) for u, w in rows}
    assert len(books) == len(rows) and not {0, 5}.intersection(books)
    signed = {u: [contacts[u][k % 8] for k in row] for u, row in books.items()}
    pred, order = GRAPH(signed)
    packets = {}
    log = []
    lengths = []
    for u, j in order:
        mark = books[u][j - 1] >> 3
        v = signed[u][j - 1]
        credit, mask, pages, reach = state[u]
        if v < 0:
            assert mask == mark
            packets[u, j] = (mask, pages, reach)
            continue
        src = pred[u, j][-1]
        bits, sent, paths = packets.pop(src)
        assert src[0] == v and mark == bits
        credit += 1
        joined = mask | bits
        keep = list(pages)
        if mask != joined and joined in PAIRS:
            idx = PAIRS.index(joined)
            assert not keep[idx]
            keep[idx] = (credit << 32) + u + 1
            if keep[idx] == TARGET and idx == 8:
                reach = 1  # zero transfers at author
        keep = tuple(x or y for x, y in zip(keep, sent, strict=True))
        # Local waiting keeps old paths. Only a delivery of the same original
        # adds paths, by one matched transfer. Bit n represents length n.
        if keep[8] == TARGET:
            reach |= paths << 1
        assert bool(reach) == (keep[8] == TARGET)
        state[u] = (credit, joined, keep, reach)
        if u == 1233:
            log.append([credit, v, list(sent), list(keep)])
            lengths.append(paths << 1)
    return log, lengths, signed.get(1233, [])


def check():
    assert sha256((HERE / "ORIGINAL_PLAN.md").read_bytes()).hexdigest() == R["PLAN"]
    assert (
        sha256((HERE / "ORIGINAL_REPEAT_PLAN.md").read_bytes()).hexdigest()
        == R["REPEAT"]
    )
    _, links, hand, _, loads, _, stored = G["LAB"]["A"]["load"]()
    old = J["archive"]("outside_work.json.gz", G["DIGEST"])
    trials = J["archive"](R["FILE"].name, DIGEST)
    tests = J["archive"](R["FOLLOW"].name, REPEAT)
    assert len(trials) == len(tests) == 4
    unmuted = {}
    for k, (rev, mute, sites, base, panel) in enumerate(trials):
        assert (rev, mute) == (bool(k // 2), bool(k % 2))
        assert sites == [4578, 4910, 3458, 204, 304]
        assert stored[rev][0] == old[rev][0] == rev
        prior = stored[rev][1]
        books = G["LAB"]["A"]["words"](prior, "low", False)
        assert plain(base) == {u: w for u, w in books.items() if w}
        contacts = {
            u: [-v for v in sides]
            + sorted((v for v in sides if v in links), reverse=rev)
            for u, sides in links.items()
        }
        labels = dict(zip(sites, [1, 2, 4, 8, 0 if mute else 16], strict=True))
        initial = {u: (0, labels.get(u, 0), (0,) * 10, 0) for u in links}
        _, _, prefix = replay(initial, base, contacts)
        assert initial[2923][0] == 5 and initial[1233][0] == 2
        assert all(not s[2][8] for s in initial.values())
        start = G["A"]["start"](links, hand, loads, prior, "low", False)
        extra = iter(tests[k])
        hist = Counter()
        jobs = {}
        assert len(panel) == 24 and len(tests[k]) == 16
        for n, (arm, i, steps, owners) in enumerate(panel):
            group, mode = divmod(n, 6)
            choice, original = old[rev][1][7 * group + mode]
            assert i == mode and arm == choice
            batches = ([arm] if arm else []) + list(G["LAB"]["PROGRAMS"][i])
            state = initial.copy()
            d, e = (start[0].copy(), start[1].copy())
            arrivals = []
            route = []
            contacts1233 = prefix.copy()
            for grants, (rows, incoming), previous in zip(
                batches, steps, original[:-1] if i >= 2 else original, strict=True
            ):
                assert plain(rows) == {u: bytes.fromhex(w) for u, w in previous}
                G["block"](links, rev, d, e, grants, rows)
                log, paths, word = replay(state, rows, contacts)
                assert log == incoming
                arrivals += log
                route += paths
                contacts1233 += word
            assert sorted([u, s[2][8]] for u, s in state.items() if s[2][8]) == owners
            if i < 2:
                u, v = ((1852, 1719), (1350, 1471))[i]
                jobs[group, u] = J["FACES"]["job"]([steps[-1][0]], u, v, links, rev)
                continue
            z = jobs[group, 1852]
            assert [
                k for rows, _ in steps for k in bytes.fromhex(dict(rows).get(2923, ""))
            ] == ([36, 34] if mute else [164, 162])
            assert links[2923][2] == 2754
            assert state[2923][0] == 6 and state[2923][2][8] == (0 if mute else TARGET)
            hit = [
                (a, v, p)
                for (a, v, s, _), p in zip(arrivals, route, strict=True)
                if s[8] == TARGET
            ]
            if mute:
                assert not owners and not hit
            else:
                late = z and i != 3
                assert hit[0][:2] == ((4, 1124) if late else (3, 1346))
                assert hit[0][2] == sum(
                    1 << j for j in range(26, 123 if late else 75, 2)
                )
            for u, (rows, incoming) in zip(R["CHALLENGES"], next(extra), strict=True):
                G["block"](links, rev, d.copy(), e.copy(), [u], rows)
                log, _, word = replay(state.copy(), rows, contacts)
                assert log == incoming
                key = rev, n, u
                if mute:
                    assert unmuted[key] == plain(rows)
                else:
                    unmuted[key] = plain(rows)
                assert contacts1233 + word == [
                    1124,
                    -1124,
                    1124,
                    -1346,
                    1346,
                    -1126,
                    1124,
                    -1124,
                    1124,
                    -1346,
                ]
                all_reads = arrivals + log
                assert [r[:2] for r in all_reads] == [[3, 1346], [4, 1124], [5, 1124]]
                bits = "".join(str(int(s[8] == TARGET)) for _, _, s, _ in all_reads)
                assert bits == (
                    "000" if mute else "101" if not z else "111" if i == 3 else "011"
                )
                if not mute:
                    raw = [
                        k
                        for word, _ in steps + [[rows, log]]
                        for k in bytes.fromhex(dict(word).get(1233, ""))
                    ]
                    assert all(
                        msg == DELIVERED and posting // 8 == 28
                        for bit, (_, _, msg, _), posting in zip(
                            bits, all_reads, raw[::2], strict=True
                        )
                        if bit == "1"
                    )
                    assert all_reads[1][3] == DELIVERED
                    # Issue after credit 4, then receipt 5. The full transmitted
                    # pages and mask match across the final exchange.
                    assert raw[-3:-1] == [226, 229 if rev else 227]
                    first, second, *_ = [
                        j for j, v, s, t in all_reads if s[8] == TARGET
                    ]
                    assert second - first == 2 - z
                hist[bits] += 1
        assert len(set((jobs[g, 1350], jobs[g, 1852]) for g in range(4))) == 4
        assert hist == ({"000": 32} if mute else {"101": 16, "111": 4, "011": 12})
        print("Reversed", rev, "Muted", mute, dict(hist))
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
