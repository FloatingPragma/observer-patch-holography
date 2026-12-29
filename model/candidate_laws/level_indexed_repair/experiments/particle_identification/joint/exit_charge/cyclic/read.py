"""Infer a five-valued source response from calibrated pairs of exterior receipts."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2]
PRIOR = runpy.run_path(str(PARTICLES / "charge/buried_target/read.py"))
PHYSICAL = runpy.run_path(str(PARTICLES / "levels.py"))
WORK = runpy.run_path(str(HERE.parent / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def calibration(data):
    sites = data["ring"] + data["rim"]
    index = {u: j for j, u in enumerate(sites)}
    doors, slots = zip(
        *[
            [[index.get(v) for v in row] for row in data["charts"][str(u)]]
            for u in sites
        ]
    )
    openings = PRIOR["OPENINGS"]
    rooted = [h for h in openings if PRIOR["rooted"](h, doors, -1)]
    assert len(rooted) == 320
    step, exit_at = {}, {}
    same_exits = {}
    for u in range(6):
        for h, words in zip(openings, data["cases"][f"-1/{u}"], strict=True):
            path = PRIOR["decode"](words, -1, u, h, doors, slots)
            if h in ((0,) * 6, (2,) * 6):
                same_exits[h, u] = len(path) - 1
            turns = Counter(path[:-1])
            step[h, u] = tuple((s + turns[v]) % 3 for v, s in enumerate(h))
            exit_at[h, u] = path[-1] - 6
        assert {step[h, u] for h in rooted} == set(rooted)
    assert all(
        (same_exits[(0,) * 6, i], same_exits[(2,) * 6, i]) == (7, 13) for i in range(6)
    )
    return doors, rooted, step, exit_at


def check_group(rooted, step):
    for h in rooted:
        for i, j in product(range(6), repeat=2):
            assert step[step[h, i], j] == step[step[h, j], i]
    # Use the pulse at 0 and the compound pulse at 0 then 1 as two standards.
    coordinates = {}
    base = rooted[0]
    for j in range(8):
        h = base
        for i in range(40):
            assert h not in coordinates
            coordinates[h] = (i, j)
            h = step[h, 0]
        assert h == base
        base = step[step[base, 0], 1]
    assert base == rooted[0] and set(coordinates) == set(rooted)
    shifts = []
    for u in range(6):
        delta = {
            (
                (coordinates[step[h, u]][0] - i) % 40,
                (coordinates[step[h, u]][1] - j) % 8,
            )
            for h, (i, j) in coordinates.items()
        }
        assert len(delta) == 1
        shifts.append(delta.pop())
    assert [i % 5 for i, j in shifts] == [1, 4, 1, 4, 1, 4]
    return coordinates, shifts


def corner_sign(u):
    return (-1) ** u if u < 6 else 0


def offsets(doors):
    values = []
    for u, row in enumerate(doors[:6]):
        prior = [0]
        for v in row:
            prior.append((prior[-1] + corner_sign(u) - corner_sign(v)) % 5)
        assert prior[-1] == 0
        values.append(prior[:3])
    return values


def chamber_phase(hands, bias):
    # All six ring stocks are one at each cleared cut and sum to zero with these signs.
    return sum(row[s] for row, s in zip(bias, hands, strict=True)) % 5


def dictionary(rooted, step, exit_at, bias, coordinates):
    def signature(h):
        return tuple((exit_at[h, i], exit_at[step[h, i], i]) for i in range(6))

    decoder = {}
    representative = {}
    singles = defaultdict(set)
    for h in rooted:
        word = signature(h)
        assert word not in decoder
        representative[word] = h
        value = chamber_phase(h, bias)
        decoder[word] = value
        singles[tuple(x for x, _ in word)].add(value)
        assert (value - chamber_phase(rooted[0], bias)) % 5 == coordinates[h][0] % 5
    assert len(singles) == 290 and sum(len(v) > 1 for v in singles.values()) == 6
    assert Counter(decoder.values()) == {i: 64 for i in range(5)}

    project = {h: representative[signature(h)] for h in PRIOR["OPENINGS"]}
    for h, match in project.items():
        assert chamber_phase(h, bias) == chamber_phase(match, bias)
        for i in range(6):
            assert exit_at[h, i] == exit_at[match, i]
            assert project[step[h, i]] == step[match, i]
    assert project[(0,) * 6] == (2,) * 6
    return decoder, project


def exit_receipts(frame, roster, ring, rim):
    """Each catcher counts receipts from its own ring neighbour."""
    return [
        bytes.fromhex(frame.get(str(v), "")).count(3 + roster[str(v)][1].index(u))
        if str(v) in roster
        else 0
        for u, v in zip(ring, rim, strict=True)
    ]


def observe(frame, roster, ring, rim):
    """Compare all bilateral tickets. Return ring-to-exit and exit-to-ring counts."""
    issued, received = Counter(), Counter()
    for name, raw in frame.items():
        u = int(name)
        out, incoming = roster[name]
        for word in bytes.fromhex(raw):
            assert word < 6
            if word < 3:
                issued[u, out[word]] += 1
            else:
                received[incoming[word - 3], u] += 1
    working = Counter(
        {edge: n for edge, n in issued.items() if not PHYSICAL["drains"](202, edge[1])}
    )
    assert working == received
    exits = [issued[u, v] for u, v in zip(ring, rim, strict=True)]
    returns = [issued[v, u] for u, v in zip(ring, rim, strict=True)]
    assert exits == exit_receipts(frame, roster, ring, rim)
    return exits, returns


def advance_hands(h, frame, ring):
    return tuple(
        (s + sum(w < 3 for w in bytes.fromhex(frame.get(str(u), "")))) % 3
        for s, u in zip(h, ring, strict=True)
    )


def check_native(data, rooted, decoder, step, exit_at, bias, project):
    ring, rim, roster = data["ring"], data["rim"], data["roster"]
    for name, (doors, slots) in roster.items():
        u = int(name)
        assert doors == [PHYSICAL["door"](202, u, k)[0] for k in range(3)]
        assert slots == sorted(
            (v for v in doors if not PHYSICAL["drains"](202, v)), reverse=True
        )
    rows = data["cases"]
    menu = {
        "blank": [],
        "rim": [6],
        "pair": [0, 1],
        "six": list(range(6)),
        **{str(u): [u] for u in range(6)},
    }
    unrooted = [h for h in PRIOR["OPENINGS"] if h not in set(rooted)]
    enrolled = unrooted[::21] + rooted[::16]
    assert len(rows) == len(enrolled) * len(menu) == 400
    results = Counter()
    pair_changed = 0
    for h in enrolled:
        before = chamber_phase(h, bias)
        for arm, inputs in menu.items():
            key = "".join(map(str, h)) + "/" + arm
            science, trials = rows[key]
            exports, returned = observe(science, roster, ring, rim)
            assert not any(returned)
            expect = h
            for u in inputs:
                if u < 6:
                    expect = step[expect, u]
            end = advance_hands(h, science, ring)
            assert end == expect and sum(exports) == sum(u < 6 for u in inputs)
            assert (chamber_phase(end, bias) - before) % 5 == sum(
                map(corner_sign, inputs)
            ) % 5
            if arm == "pair":
                assert project[end] != project[h]
                pair_changed += 1
            if arm == "six":
                assert project[end] == project[h] and exports == [1] * 6
                if h in rooted:
                    assert end == h
            signature = []
            assert len(trials) == 6
            for repeat in trials:
                assert len(repeat) == 2
                hits = []
                for frame in repeat:
                    _, incoming = observe(frame, roster, ring, rim)
                    assert not any(incoming)
                    # The corresponding zero-, one- and two-probe matched copies differ by
                    # this arrival on the catcher's own book. No global arrival dates enter.
                    counts = exit_receipts(frame, roster, ring, rim)
                    assert sum(counts) == 1
                    hits.append(counts.index(1))
                signature.append(tuple(hits))
            signature = tuple(signature)
            # The decoder sees twelve external exits only. Compare to the price-free local
            # phase and to the archived launch table *after* looking up the external reading.
            inferred = decoder[signature]
            assert inferred == chamber_phase(end, bias)
            assert signature == tuple(
                (exit_at[end, j], exit_at[step[end, j], j]) for j in range(6)
            )
            results["decoded", arm] += 1
    assert results == {("decoded", arm): 40 for arm in menu}
    print("All 400 post-science readings decoded from exterior arrivals.")
    assert pair_changed == len(enrolled)
    h = tuple(data["longOpening"])
    start = chamber_phase(h, bias)
    returns = 0
    first = None
    for n, frame in enumerate(data["longRun"], 1):
        _, incoming = observe(frame, roster, ring, rim)
        if any(incoming) and first is None:
            first = n
        returns += sum(corner_sign(i) * k for i, k in enumerate(incoming))
        h = advance_hands(h, frame, ring)
        assert (chamber_phase(h, bias) - start) % 5 == (n + returns) % 5
        if n == 5:
            assert returns == 0 and chamber_phase(h, bias) == start
            assert h != tuple(data["longOpening"])
    assert len(data["longRun"]) == 40 and (first, returns) == (8, 3)
    assert h != tuple(data["longOpening"])
    print(
        "Unrestricted forty-grant train: first returning rim payment at grant",
        first,
        "signed return sum",
        returns,
        "final phase change",
        (40 + returns) % 5,
        "all ready doors restored",
        h == tuple(data["longOpening"]),
    )


def compare_travellers(ring, rim, bias):
    old = load(HERE.parent / "books.json.gz")
    assert old["ring"] == ring and old["rim"] == rim
    for arm, i in (("forward", 0), ("forward", 3), ("reverse", 2), ("reverse", 5)):
        row = old["cases"][f"{arm}/{i}"]
        # track works over ordinary numbers. Check the independently paid doors and stocks
        # directly, retaining the modulo-five period when the third door wraps.
        prices = WORK["PRICES"]
        roster = old["roster"]
        traffic, credits = Counter(), Counter()
        initial = prices(row["cold"], roster, traffic, credits)
        ledger = Counter({ring[i]: corner_sign(i)})

        def meter(panel):
            recorded = prices(panel, roster, traffic, credits)
            local = {}
            for j, u in enumerate(ring):
                (n, h), (a, b) = recorded[u], initial[u]
                value = ((n - a) * corner_sign(j) + bias[j][h] - bias[j][b]) % 5
                if value:
                    local[u] = value
                assert value == ledger[u] % 5
            assert sum(local.values()) % 5 == corner_sign(i) % 5
            return local

        assert meter(row["admission"]) == {ring[i]: corner_sign(i) % 5}
        for k, cut in enumerate(row["cuts"], 1):
            assert len(cut["entries"]) == 2
            sender = next(
                int(h) for h, s in cut["entries"].items() if bytes.fromhex(s)[0] < 3
            )
            d = bytes.fromhex(cut["entries"][str(sender)])[0]
            payee = roster[str(sender)][0][d]
            word = bytes.fromhex(cut["entries"][str(payee)])
            assert word == bytes([3 + roster[str(payee)][1].index(sender)])
            traffic[sender, payee] += 1
            credits[payee] += 1
            sign = corner_sign(ring.index(payee)) if payee in ring else 0
            ledger[sender] -= sign
            ledger[payee] += sign
            local = meter(cut["panel"])
            if k == 1:
                s = corner_sign(i)
                assert local == {sender: 2 * s % 5, payee: -s % 5}
        assert payee in rim and local


def main():
    archive = load(PARTICLES / "charge/buried_target/books.json.gz")
    doors, rooted, step, exit_at = calibration(archive)
    coords, shifts = check_group(rooted, step)
    bias = offsets(doors)
    decoder, project = dictionary(rooted, step, exit_at, bias, coords)
    data = load(HERE / "books.json.gz")
    assert data["ring"] + data["rim"] == archive["ring"] + archive["rim"]
    check_native(data, rooted, decoder, step, exit_at, bias, project)
    compare_travellers(data["ring"], data["rim"], bias)
    print("Source shifts in the two measured cyclic responses:", shifts)
    print(
        "Six double challenges distinguish all 320 openings. Four paid flights verify the fivefold sign transfer."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
