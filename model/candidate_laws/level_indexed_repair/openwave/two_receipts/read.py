"""Read response tables on independent openings, then consume each table once per visit."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HELD = HERE.parent / "charge/junctions/return_probe/held"
P = run_path(str(HELD / "predict.py"))
SITES = range(38)
N = 38
BASE = "d6a4962d3e9aae0a212c39cb0349ad179e2ef731c4c7d25921e8f14dfa70c465"
CAL = "2fc98f2be9832aa06fae672a2d939e93af65deb2ddf156c96a18aa12b466836b"
TEST = "49659e7ec3b9733e11e98b6f010d783df1ef55b2a5b5621e1f753d54eecc5e88"


def read(path, expected, packed=False):
    data = path.read_bytes()
    if not packed:
        data = decompress(data)
    assert sha256(data).hexdigest() == expected
    return json.loads(decompress(data) if packed else data)


def init(near, order, before):
    pointer = P["measured_hands"](before, near, order)
    words = [bytearray.fromhex(z) for z in before]
    prior = [[c % 8 for c in w if c % 8 >= 3] for w in words]
    for w in words:
        assert all(c >> 3 == 31 for c in w[-2:])
        assert all(c >> 3 == 31 for c in [c for c in w if c % 8 >= 3][-3:])
    return pointer, words, prior


def key(u, stock, live):
    pointer, words, prior = live
    a, b = words[u][-2:]
    return (u, stock[u], pointer[u], a % 8, b % 8, *prior[u][-2:])


def receive(near, order, live, stock, sent):
    _, words, prior = live
    for v in SITES:
        for j, u in enumerate(order[v]):
            if (u, v) in sent:
                words[v].append(251 + j)
                prior[v].append(3 + j)
                stock[v] += 1
                sent.remove((u, v))
    assert not sent


def issue(near, live, stock, sent, u, count):
    pointer, words, _ = live
    out = []
    for _ in range(count):
        d = pointer[u]
        v = near[u][d]
        assert stock[u] and (u, v) not in sent
        if v < N:
            sent.add((u, v))
        out.append((d, v))
        words[u].append(248 + d)
        pointer[u] = (d + 1) % 3
        stock[u] -= 1
    return tuple(out)


def learn(near, order, trials):
    table, longer = {}, set()
    hits = Counter()
    for seed, f, donors, lane, before, sizes, after in trials:
        assert seed != 5007 and len(set(donors)) in (18, 19)
        live = init(near, order, before)
        stock = [1 + (u in donors) for u in SITES]
        cuts = bytes.fromhex(sizes)
        assert len(cuts) % N == 0
        idle = 0
        for i in range(0, len(cuts), N):
            assert idle < 2
            old = [len(w) for w in live[1]]
            sent = set()
            for u in range(lane, N, 2):
                k = key(u, stock, live)
                n = cuts[i + u]
                out = issue(near, live, stock, sent, u, n)
                if k[1] in (1, 2):
                    assert table.setdefault(k, out) == out
                    longer.add((*k, live[2][u][-3]))
                    hits[k[1]] += 1
            receive(near, order, live, stock, sent)
            assert (
                bytes(len(w) - n for w, n in zip(live[1], old, strict=True))
                == cuts[i : i + N]
            )
            idle = 0 if any(cuts[i : i + N]) else idle + 1
            lane = 1 - lane
        assert idle == 2 and stock == [1] * N
        assert [w.hex() for w in live[1]] == [
            a + b for a, b in zip(before, after, strict=True)
        ]
    return table, longer, hits


def route(near, order, before, table, longer, donor, lane, seen, gaps):
    live = init(near, order, before)
    stock = [1 + (u == donor) for u in SITES]
    places = [donor]
    cuts = bytearray()
    idle = 0
    while idle < 2:
        assert len(places) < 10000
        old = [len(w) for w in live[1]]
        sent = set()
        for u in range(lane, N, 2):
            k = key(u, stock, live)
            assert k in table, k
            seen.add(k)
            out = table[k]
            wide = (*k, live[2][u][-3])
            if wide not in longer and k[1] == 2 and k[4] >= 3:
                d = k[2]
                if max(near[u][d], near[u][(d + 1) % 3]) < N:
                    gaps.setdefault(wide, (donor, len(places) - 1, len(live[2][u])))
            assert len(out) == stock[u] - 1
            assert issue(near, live, stock, sent, u, len(out)) == out
            if out:
                assert u == places[-1]
                places.append(out[0][1])
        receive(near, order, live, stock, sent)
        cuts.extend(len(w) - n for w, n in zip(live[1], old, strict=True))
        idle = 0 if any(cuts[-N:]) else idle + 1
        lane = 1 - lane
    assert places[-1] >= N and stock == [1] * N
    suffix = [w.hex()[len(b) :] for w, b in zip(live[1], before, strict=True)]
    return places, cuts.hex(), suffix


CHALLENGE = "ea6442db079dcad469a7f37b47014ed8becfc1ac449303a173cf5c93546d3021"


def third_payer(near, order, before, forecast, longer, gaps):
    wide = (19, 2, 0, 2, 3, 4, 3, 4)
    assert wide not in longer and gaps[wide] == (0, 5, 92)
    assert order[19] == [10, 16, 30] and near[19] == [10, 30, 16]
    assert forecast[2][:6] == [0, 3, 12, 15, 10, 19]
    # Prefix from source 0 through the fifth handoff, stopping before 19 pays.
    live = init(near, order, before)
    stock = [1 + int(v == 0) for v in SITES]
    for u in forecast[2][:5]:
        sent = set()
        issue(near, live, stock, sent, u, 1)
        receive(near, order, live, stock, sent)
    assert (*key(19, stock, live), live[2][19][-3]) == wide
    sent = set()
    assert issue(near, live, stock, sent, 19, 2) == ((0, 10), (1, 30))
    receive(near, order, live, stock, sent)
    assert stock == [1 + (v in (10, 30)) - (v == 19) for v in SITES]

    challenge = read(HERE / "challenge.json.gz", CHALLENGE)
    seed, f, group, lane, books, cuts, tape = challenge[0]
    assert (seed, f, lane) == (5258, 0, 1) and group == list(range(0, 38, 2))
    out, contexts, _ = learn(near, order, challenge)
    assert wide in contexts and out[wide[:-1]] == ((0, 10),)
    assert bytes.fromhex(cuts)[19 : 9 * 38 : 38] == bytes([0, 1, 1, 2, 2, 1, 1, 1, 1])
    b = bytes.fromhex(books[19]) + bytes.fromhex(tape[19])[:10]
    assert [c % 8 for c in b[-3:]] == [2, 3, 0]
    payers = [order[19][c % 8 - 3] for c in b if c % 8 >= 3]
    assert len(payers) == 93 and payers[-3:] == [16, 16, 10]
    print("Third payer control: 19 at receipt 93 issued once to 10.")


def ordinary_encounters(books):
    b = bytes.fromhex(books[19])
    balance = 4
    payers = []
    for j, c in enumerate(b):
        if c % 8 >= 3:
            balance += 1
            payers.append(c % 8)
        else:
            if (
                balance == 2
                and c % 8 == 0
                and j >= 2
                and b[j - 2] == 250
                and b[j - 1] in (251, 253)
            ):
                yield (j, len(payers), tuple(payers[-3:]))
            balance -= 1


def further(near, order, before, forecasts, longer, gaps, trials):
    wide = (19, 2, 0, 2, 5, 4, 5, 4)
    assert wide not in longer and gaps[wide] == (26, 23, 92)
    initial = [(r[0], *z) for r in trials for z in ordinary_encounters(r[4])]
    assert any(s == 5497 and n == 79 and taps == (4, 4, 3) for s, _, n, taps in initial)
    assert all(taps != (4, 4, 5) for _, _, _, taps in initial)
    assert all(taps != (4, 4, 5) for _, _, taps in ordinary_encounters(before))
    path = forecasts[0, 26][2]
    assert path[22:24] == [30, 19]
    live = init(near, order, before)
    stock = [1 + int(v == 26) for v in SITES]
    for u in path[:23]:
        paid = set()
        issue(near, live, stock, paid, u, 1)
        receive(near, order, live, stock, paid)
    assert (*key(19, stock, live), live[2][19][-3]) == wide
    paid = set()
    assert issue(near, live, stock, paid, 19, 2) == ((0, 10), (1, 30))
    receive(near, order, live, stock, paid)
    assert stock == [1 + (v in (10, 30)) - (v == 19) for v in SITES]
    extra = read(
        HERE / "extra.json.gz",
        "033ccf2c5c110cb4cc62a331635754d404b7196b64e461551d4f2950d853028c",
    )
    assert extra[0][:3] == [5129, 0, [u for u in range(1, 38, 2) if u != 5]]
    out, keys, _ = learn(near, order, extra)
    assert wide in keys and out[wide[:-1]] == ((0, 10),)
    _, _, _, lane, books, cuts, tape = extra[0]
    b = bytes.fromhex(books[19])
    new = bytes.fromhex(tape[19])
    for t, n in enumerate(bytes.fromhex(cuts)[19::N]):
        if (lane + t) % 2 and n and sum(z % 8 >= 3 for z in b) == 105:
            assert n == 1 and new[0] == 248
            assert b[-2:] == bytes([250, 253])
            assert [z % 8 for z in b if z % 8 >= 3][-3:] == [4, 4, 5]
            break
        b, new = b + new[:n], new[n:]
    else:
        raise AssertionError("Missing control issue at credit 105")
    print("Additional control at 5129: one issue to 10.")


def forecast():
    base = read(HELD / "calibration.json.gz", BASE, True)
    near = base["near"]
    cal = read(HERE / "calibration.json.gz", CAL)
    settings = json.loads((HERE / "settings.json").read_bytes())
    assert len(settings) == len(cal) == 55
    assert len({s for _, s, _, _ in settings}) == 47
    assert len({(f, s) for f, s, _, _ in settings}) == 54
    assert Counter(len(r[2]) for r in cal) == {18: 2, 19: 53}
    for row, (f, seed, p, omit) in zip(cal, settings, strict=True):
        assert row[:3] == [seed, f, [u for u in range(p, N, 2) if u != omit]]
    forecasts = {}
    for f in range(2):
        order = base["priority"][f]
        trials = [r for r in cal if r[1] == f]
        table, longer, hits = learn(near, order, trials)
        (before,) = [
            r["books"]
            for r in base["openings"]
            if r["seed"] == 5007 and r["reverse"] == f
        ]
        seen = set()
        gaps = {}
        lengths = []
        for u in SITES:
            for lane in (0, 1):
                places, cuts, books = route(
                    near, order, before, table, longer, u, lane, seen, gaps
                )
                assert forecasts.setdefault((f, u), [before, books, places, {}])[
                    :3
                ] == [before, books, places]
                forecasts[f, u][3][lane] = cuts
            lengths.append(len(places) - 1)
        assert len(gaps) == (14, 12)[f]
        assert len(seen) == (505, 507)[f] and len(table) == (2070, 2112)[f]
        assert (sum(lengths), min(lengths), max(lengths)) == (1879, 13, 81)
        if f == 0:
            third_payer(near, order, before, forecasts[f, 0], longer, gaps)
            further(near, order, before, forecasts, longer, gaps, trials)
        print("priority", f, "trials", len(trials), "measured", len(table), hits)
        print(
            "needed",
            len(seen),
            Counter(k[1] for k in seen),
            "paths",
            sum(lengths),
            min(lengths),
            max(lengths),
        )
        print("third payer gaps", len(gaps), list(gaps.items())[:2])
    return forecasts


def check():
    expected = forecast()
    assert sha256(P["packed"](list(expected.values()))).hexdigest() == (
        "80904663826315bd6417ea248d8a73344c363e99ff76e78ca5caba91f9325533"
    )
    tests = read(HERE / "singles.json.gz", TEST)
    done = set()
    for seed, f, group, lane, initial, cuts, actual in tests:
        (u,) = group
        assert seed == 5007 and lane in (0, 1) and (f, u) not in done
        before, books, places, plans = expected[f, u]
        assert before == initial and plans[lane] == cuts and books == actual
        assert expected[1 - f, u][2] == places
        done.add((f, u))
    assert done == expected.keys()
    print("Exact native replays", len(done))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
