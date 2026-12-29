"""Compare a passive signed ledger with paid 85-door and 12-site work assays."""

from collections import Counter
import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
field = runpy.run_path(str(PI / "joint/collective_field/read.py"))
load, merge, hands, price, meter, signed, decode = (
    field[k]
    for k in ("load", "merge", "hands", "price", "meter", "signed", "read_books")
)
DIGITS = ("000000", "222222", "020202", "202020", "111111")


def measured(panel, roster, sites, offsets):
    hands85 = hands(panel["doors"], roster, set(offsets))
    assert set(map(int, panel["work"])) == set(sites)
    work = {}
    for u in sites:
        work[u] = price(panel["work"][str(u)], roster, u)
        assert u not in hands85 or hands85[u] == work[u][1]
    return hands85, work


def relative(panel, ref, sites, roster, q, offsets):
    doors, work = measured(panel, roster, sites, offsets)
    hand0, work0 = ref
    result = {}
    for u, row in offsets.items():
        # Only the twelve science stations are funded or touched by a payment.
        dn = work[u][0] - work0[u][0] if u in work else 0
        val = signed(q.get(u, 0) * dn + row[doors[u]] - row[hand0[u]])
        if val:
            result[u] = val
    return work, result


def review(run, full, ring, rim, cal):
    sites = ring + rim
    corners = ring[1::2]
    roster = run["roster"]
    q, offsets = meter(roster, cal["support"], cal["reporters"])
    assert len(q) == 36 and len(offsets) == 85
    assert [signed(q.get(z, 0)) for z in ring] == [0, -1, 0, 1, 0, -1]
    assert [signed(q.get(z, 0)) for z in rim] == [-1, 0, 0, 0, 0, 0]
    assert full["blank"] == [] and len(full["flights"]) == 729
    assert all(full["roster"][str(j)] == roster[str(j)] for j in sites)
    assert set(run["rows"]) == set(DIGITS)
    evidence = {}
    for digits in DIGITS:
        arm = run["rows"][digits]
        initial = {j: int(v) for j, v in zip(ring, digits, strict=True)}
        ref = measured(arm["blank"], roster, sites, offsets)
        assert all(ref[0][j] == initial.get(j, 0) for j in offsets)
        assert all(ref[1][j] == (int(j in ring), initial.get(j, 0)) for j in sites)
        assert set(map(int, arm["cases"])) == set(corners)
        for idx, src in enumerate(corners):
            case = arm["cases"][str(src)]
            assert case["admissions"] == [src]
            words = merge(case["frames"])
            code = full["flights"][int(digits, 3)][idx]
            assert full["books"][code] == [words.get(str(j), "") for j in sites]
            stock = Counter([*ring, src])
            hand = Counter(initial)
            charge = Counter({src: q[src]})
            visits = Counter([src])
            path = [src]
            cuts = {0, len(case["frames"])} | {
                j for j in (1, 2, 4) if j <= len(case["frames"])
            }
            assert cuts == set(map(int, case["cuts"]))
            for k in range(len(case["frames"]) + 1):
                if k:
                    prev = path[-1]
                    local, paid = decode(case["frames"][k - 1], roster)
                    ((u, v, tag),) = paid
                    assert u == prev and tag == 0 and paid[u, v, tag] == 1
                    assert local == {u: [("out", v, 0)], v: [("in", u, 0)]}
                    assert (
                        stock[u] == 2 and v == roster[str(u)][0][hand[u]] and v in sites
                    )
                    stock[u] -= 1
                    stock[v] += 1
                    hand[u] = (hand[u] + 1) % 3
                    charge[u] -= q.get(v, 0)
                    charge[v] += q.get(v, 0)
                    path.append(v)
                    if v in corners:
                        visits[v] += 1
                v = path[-1]
                active = {j: n for j, n in stock.items() if n > 1}
                assert active == ({v: 2} if v in ring else {})
                ledger = {j: signed(n) for j, n in charge.items() if signed(n)}
                assert signed(sum(ledger.values())) == signed(q[src])
                if v in corners:
                    assert all(
                        ledger.get(j, 0) == signed(q[j] * visits[j]) for j in corners
                    )
                if k not in cuts:
                    continue
                work, survey = relative(
                    case["cuts"][str(k)], ref, sites, roster, q, offsets
                )
                assert work == {j: (stock[j], hand[j]) for j in sites}
                assert survey == ledger
                if k in (2, 4) and v in corners:
                    assert survey != {v: signed(q[src])}
                evidence[digits, src, k] = (
                    v,
                    tuple(sorted(survey.items())),
                    tuple(path),
                )
            assert path[-1] in rim
            if digits == "111111":
                assert len(path) == 2 and path[-1] == rim[ring.index(src)]
            if digits == "202020":
                assert len(path) == 4 and path[2] == src
            if digits == "020202":
                assert path[2] == src and path[4] != src
    return evidence


def main(full_file):
    data = load(HERE / "books.json.gz")
    full = load(full_file)
    cal = load(PI / "joint/recurring_charge/books.json.gz")
    ring, rim = data["ring"], data["rim"]
    assert ring == full["ring"] and rim == full["rim"] and len(set(ring + rim)) == 12
    assert len(data["runs"]) == len(full["priorities"]) == 2
    reads = [
        review(run, prior, ring, rim, cal)
        for run, prior in zip(data["runs"], full["priorities"], strict=True)
    ]
    assert reads[0] == reads[1]
    q = {ring[1]: -1, ring[3]: 1, ring[5]: -1}
    landings = Counter()
    local_match = Counter()
    for (digits, src, k), (v, survey, path) in reads[0].items():
        if k in (2, 4) and v in q:
            landings[k] += 1
            local_match[k] += dict(survey).get(v, 0) == q[src]
    assert landings == {2: 12, 4: 9} and local_match == {2: 2, 4: 3}
    print(
        f"Per priority at two and four transfers: {landings[2]} and {landings[4]} surveyed corner landings. Local source-sign matches: {local_match[2]}, {local_match[4]}; complete colocation: 0, 0."
    )
    for k in (0, 1, 2, 4):
        v, survey, path = reads[0]["000000", ring[1], k]
        print(
            f"opening 0, source {ring[1]}, transfer {k}: work at {v}; signed changes {dict(survey)}."
        )
    # Identical three-corner readings can result from opposite signed launches
    # ending with one unit at the same negative corner on the fourth payment.
    for target in (ring[1], ring[5]):
        records = [
            (src, dict(survey))
            for (digits, src, k), (v, survey, path) in reads[0].items()
            if digits in ("000000", "222222") and k == 4 and v == target
        ]
        assert len(records) == 2 and {q[src] for src, survey in records} == {-1, 1}
        assert all({j: survey.get(j, 0) for j in q} == q for src, survey in records)
        assert records[0][1] != records[1][1]
        if target == ring[5]:
            assert all(survey[ring[2]] == q[src] for src, survey in records)
    print(
        "Opposite sources give the same three-corner signed panel at the same two negative work targets. Their complete measured inventories differ."
    )
    print(
        "30 full words matched to the exhaustive releases; all 85 signed and 12 holding/door surveys passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        type=Path,
        default=HERE.parent / "signed/books.json.gz",
        help="exhaustive odd-start archive",
    )
    main(parser.parse_args().full)
