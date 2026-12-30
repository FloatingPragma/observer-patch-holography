"""Transport the complete 1940 flight, restored-work record and local burst tests."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
G = run_path(str(PI / "levels.py"))
REST = run_path(str(HERE.parent / "read.py"))
load, door, drains = REST["load"], G["door"], G["drains"]
REF = 202


def coordinates(u):
    root, tail = divmod(u // 2, 4**REF)
    return root, tail, u % 2


def image(u, level):
    root, tail, lane = coordinates(u)
    assert tail < 4**level
    return 2 * (root * 4**level + tail) + lane


def peers(u):
    return tuple(door(REF, u, i)[0] for i in range(3))


def inbound(u):
    return sorted(v for v in peers(u) if not drains(REF, v))


def signed_meter(optical, prefixes):
    meter = run_path(str(optical / "opened_x_read.py"))
    data = load(optical / "opened_x.json.gz")
    h = meter["calibrate"](data["settings"])
    meter["flights"](data["flights"], h)
    assert (h[meter["D"]], h[meter["M"]], h[meter["X"]]) == (-1, -2, -3)
    core, out = set(meter["CORE"]), meter["OUT"]
    assert len(core) == 8 and len(out) == 9 and not core & out
    assert len(data["settings"]) == 48 and len(data["flights"]) == 12
    charts = core | out

    def contact(u, sent, got):
        assert 0 <= sent < 3 and 3 <= got < 6
        v = peers(u)[sent]
        priority = inbound(v)
        if v == meter["M"]:
            priority.reverse()
        assert priority[got - 3] == u and meter["SLOT"](u, v) == got
        charts.update((u, v))

    # These are every possible payment in the four-grant-per-worker warm-up
    # and controlled batches. Only the eight workers have permission to issue.
    for u in core:
        assert tuple(meter["peers"](u)) == peers(u)
        for sent, v in enumerate(peers(u)):
            contact(u, sent, meter["SLOT"](u, v))

    def assay(panel):
        for key, (free, price, rescue) in panel.items():
            assert price in (1, 2)
            for sent, got in (*free, rescue):
                contact(int(key), sent, got)

    for row in data["settings"].values():
        assert (
            set(map(int, row["internal"])) == core
            and set(map(int, row["exits"])) == out
        )
        assay(row["opening"])
        assay(row["final"])
    for row in data["flights"].values():
        for step in ("before", "available", "after", "clear"):
            assay(row[step])
    for sense in (-1, 1):
        for case in ("flight", "last", "blank"):
            old = prefixes[f"{sense}/{case}"]
            for step in ("base", "final" if case == "blank" else "at_D"):
                assay(old["prices"][step])
    return charts


def local_transfer(owners):
    roster = {u: peers(u) for u in owners}
    nearby = owners | {v for vs in roster.values() for v in vs}
    # Each physical contact, including its reciprocal slot, resolves below
    # the tenth child digit without inspecting the parent tile or root.
    for u, ds in roster.items():
        tile, tail = divmod(u // 2, 4**10)
        for k, v in enumerate(ds):
            other, back = G["peer"]({}, 10, tail, k)
            assert v == 2 * (tile * 4**10 + other) + 1 - u % 2
            assert G["peer"]({}, 10, other, back) == (tail, k)
    assert max(nearby) // 2 < min(h * 4**13 // 4**REF for h in G["source_homes"])
    assert 139 + 7 * 257 < 20 * 4**10
    assert G["peer"]({}, 1, 0, 1)[0] < min(nearby) // 2
    for level in (10, 11, 12, 13):
        assert not G["compare"](roster, level, G["fixed"])
        assert max(G["protected"](level) & {u // 2 for u in nearby}, default=0) == 0
    return len(roster)


def main():
    optical = REST["OPT"]
    prefixes = load(optical / "paired_star.json.gz")["trials"]
    shots = load(optical / "opened_x.json.gz")["flights"]
    rest = load(HERE.parent / "books.json.gz")
    owners, touched, short = set(), set(), set()
    signed = signed_meter(optical, prefixes)
    x, alt = 32676889, 32676893
    for sense in (-1, 1):
        for mode, src in (("flight", 1940), ("last", 32676891)):
            key = f"{sense}/{mode}"
            bill = rest[key]
            for u, (doors, priority) in bill["roster"].items():
                u = int(u)
                assert tuple(doors) == peers(u) and priority == inbound(u)
                owners.add(u)
            for dest, record in ((x, bill["ref"]), (alt, bill["diverted"]["ref"])):
                shot = shots[f"{key}/{dest}"]
                tape = bytes.fromhex(prefixes[key]["prefixes"]["at_D"]) + bytes(
                    shot["pay"][2:]
                )
                assert sha256(tape).hexdigest() == record["prefix"]
                assert len(tape) == 2 * record["payments"]
                assert record["start"] == shot["source"] == src
                assert record["payments"] == (5168 - sense if mode == "flight" else 4)
                path = [src]
                first, issues = {}, Counter()
                for sent, got in zip(tape[::2], tape[1::2], strict=True):
                    u = path[-1]
                    v, back = door(REF, u, sent)
                    assert door(REF, v, back) == (u, sent)
                    assert (
                        3 <= got < 6 and not drains(REF, v) and inbound(v)[got - 3] == u
                    )
                    assert (first.setdefault(u, sent) + issues[u]) % 3 == sent
                    issues[u] += 1
                    path.append(v)
                assert path[-3:] == record["last"] == [32676891, 32676894, dest]
                assert dest not in first
                # One surplus stops at a vacancy. A disclosed post-flight
                # stock/door at a meter site must reconcile with its launch.
                after = bill["first"] if dest == x else bill["diverted"]["first"]
                receipts = Counter(path[1:])
                for name, (n, hand) in after.items():
                    u = int(name)
                    initial = n - receipts[u] + issues[u] - int(u == src)
                    assert initial in (0, 1)
                    if u in first:
                        assert initial == 1 and (first[u] + issues[u]) % 3 == hand
                    if u == dest:
                        assert initial == 0 and n == 1
                touched.update(path)
                if mode == "last":
                    short.update(path)
    assert len(touched) == 5171 and len(owners) == 25
    local = local_transfer(short | owners | signed)
    assert sorted(rest[f"{s}/flight"]["ref"]["payments"] for s in (-1, 1)) == [
        5167,
        5169,
    ]

    burst = load(HERE / "books.json.gz")
    for u, (doors, priority) in burst["charts"].items():
        u = int(u)
        assert tuple(doors) == peers(u) and priority == inbound(u)
        owners.add(u)
    for row in burst["rows"].values():
        tests = [*row["steps"], row["release"]]
        for panel in row["stages"]:
            for free, rescue in panel.values():
                tests.extend(free)
                tests.extend(rescue)
        for t in tests:
            if t:
                u, v, sent, got, debit, credit = t
                assert peers(u)[sent] == v and inbound(v)[got - 3] == u
                assert debit > 0 and credit > 0
                owners.update((u, v))
    assert len(burst["rows"]) == 30
    narrow, wide = (burst["free"][w] for w in ("3", "4"))
    assert sum(narrow[k] != wide[k] for k in narrow) == 18
    for free in (narrow, wide):
        for sense in (-1, 1):
            for arm in ("optical", "direct", "vacant"):
                assert (
                    free[f"{sense}/{arm}/two"]
                    == free[f"{sense}/{arm}/separate"]
                    == free[f"{sense}/{arm}/substitute"]
                )

    roster = {u: peers(u) for u in touched | owners | signed}
    nearby = set(roster) | {v for vs in roster.values() for v in vs}
    tails = {}
    for u in nearby:
        root, tail, _ = coordinates(u)
        tails[root] = max(tails.get(root, 0), tail)
    assert tails == {0: 16680449, 1: 14, 2: 48, 3: 3, 4: 3}
    assert len({image(u, 12) for u in nearby}) == len(nearby)
    # Inserting one extra corner child respects both root-crossing slots.
    for root in tails:
        assert G["faces"][root][0] == 0 and G["roots"][root][1][0] not in tails
        for k in (0, 2):
            v, back = door(0, 2 * root, k)
            assert v // 2 in tails and door(1, 8 * root, k) == (8 * (v // 2) + 1, back)
    assert pow(4, 8, 257) == 1
    # After level 12 the only designated source in these roots lies beyond
    # the entire measured root-0 chart and moves farther out with refinement.
    interior = [h for h in G["source_homes"] if h // 4**REF in tails]
    assert len(interior) == 1 and interior[0] // 4**REF == 0
    assert interior[0] * 4**13 // 4**REF > tails[0]
    # Eight residue-139 homes already exist. At most seven are protected.
    assert 139 + 7 * 257 < 20 * 4**12
    for level in range(12, 21):  # includes 12 separately and a full cycle above it
        assert not G["compare"](roster, level, image)
        assert image(door(REF, 0, 1)[0], level) == door(level, 0, 1)[0]
    print(
        f"{len(roster)} full contact charts and {len(nearby)} sites including neighbors agree from level 12."
    )
    print(
        "Both long flights, diversion, restored-work bills and all 30 local burst trials transfer."
    )
    print(
        f"Four standards predict X = −3. The short flight, meter and work bill fit {local} charts from level 10."
    )
    print(
        "Later remote tapes differ between the two reference collars in 18/30 trials."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
