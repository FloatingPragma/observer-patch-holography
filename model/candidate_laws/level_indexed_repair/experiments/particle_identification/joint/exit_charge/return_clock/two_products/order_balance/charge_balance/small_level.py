"""Which globally grounded ternary meters can compare the complete Level 1 apparatus?

Every working register satisfies sum(q_neighbours)=0 in F3, and its three
neighbours all lie on the other lane. Thus the complete two-lane space consists
of two independent copies of the one-home kernel. Enumerate *both* copies,
not just the diagonal lane assignment. The 202 comparison uses the independently
paid 36-site standard. A=+1 fixes a common orientation; the following data do
not assert that the physical law selects this charge as electromagnetism.
"""

from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
BIG = runpy.run_path(str(HERE / "compact.py"))
SMALL = runpy.run_path(str(PI / "families/face_returns/small_charge/profile.py"))
FIELD = runpy.run_path(str(PI / "joint/collective_field/read.py"))
ANCHORS = (3, 4, 7, 8, 9, 10)


def all_profiles(sites, target):
    graph, drains = SMALL["geometry"](1)
    basis = SMALL["kernel"](graph)
    assert len(graph) == 79 and drains == {79} and len(basis) == 4
    lane_profiles = [
        {u: sum(k * m[u] for k, m in zip(c, basis, strict=True)) % 3 for u in graph}
        for c in product(range(3), repeat=4)
    ]
    assert len({tuple(row.values()) for row in lane_profiles}) == 81
    twelve, selected = set(), []
    for left, right in product(lane_profiles, repeat=2):
        q = tuple((right if u % 2 else left)[u // 2] for u in sites)
        assert q[18] == (q[3] - q[8] + q[10]) % 3
        assert q[19] == (q[3] + q[8] - q[10]) % 3
        twelve.add(q[:12])
        anchors = all(q[i] == target[i] for i in ANCHORS)
        assert anchors == (q[:12] == target[:12])
        if anchors:
            selected.append(
                {
                    2 * h + lane: v
                    for lane, m in enumerate((left, right))
                    for h, v in m.items()
                    if v
                }
            )
    assert len(twelve) == 729 and len(selected) == 9
    diffs = [
        {i for i, u in enumerate(sites) if q.get(u, 0) != target[i]} for q in selected
    ]
    assert set.intersection(*diffs) == {18, 19} and min(map(len, diffs)) == 2
    return selected


def inventories(q, roster, u, reading):
    n, h = reading
    doors = roster[str(u)][0]
    return (n * q.get(u, 0) + sum(q.get(u, 0) - q.get(v, 0) for v in doors[:h])) % 3


def verify_probes(records, original, profiles):
    roster = records["roster"]
    sites = original["sites"]
    cashier = sites[9]
    for name, row in records["cases"].items():
        assert row["science"] == original["records"][name]["science"]
        assert (
            sum(
                len(bytes.fromhex(stage.get(str(cashier), "")))
                for stage in row["science"]
            )
            == 1
        )
        assert all(
            not stage.get(str(u)) for u in sites[18:20] for stage in row["science"]
        )
        for i in ANCHORS:
            u = sites[i]
            pair = [
                FIELD["price"](p[str(u)], roster, u) for p in row["anchors"][str(u)]
            ]
            (n, h), (m, k) = pair
            assert m == n + 1 and h == k
            for q in profiles:
                v0, v1 = [inventories(q, roster, u, x) for x in pair]
                assert (v1 - v0) % 3 == q.get(u, 0)
        for recipient, (before, words, after) in zip(
            sites[18:20], row["payments"], strict=True
        ):
            paid = FIELD["tickets"](words, roster)
            assert paid == {(cashier, recipient): 1}
            readings = {}
            for u in (cashier, recipient):
                p0, p1 = (FIELD["price"](p[str(u)], roster, u) for p in (before, after))
                n, h = p0
                m, k = p1
                if u == recipient:
                    assert (n, m, h) == (0, 1, k)
                else:
                    assert (n, m, k) == (2, 1, (h + 1) % 3)
                    assert roster[str(u)][0][h] == recipient
                readings[u] = p0, p1
            for q in profiles:
                gain = q.get(recipient, 0)
                for u, expected in ((cashier, -gain), (recipient, gain)):
                    v0, v1 = [inventories(q, roster, u, x) for x in readings[u]]
                    assert (v1 - v0) % 3 == expected % 3


def main():
    old = BIG["load"](HERE.parent / "continuation.json.gz")
    records = BIG["load"](HERE / "small_books.json.gz")
    q, _ = BIG["measured_standard"]()
    little, large = (old[k]["sites"] for k in ("1", "202"))
    target = tuple(q.get(u, 0) for u in large)
    assert len(little) == len(large) == 24
    assert [little[i] for i in (3, 8, 10, 18, 19)] == [13, 41, 11, 55, 57]
    assert [large[i] for i in (3, 8, 10, 18, 19)] == [
        33360896,
        33363974,
        32674310,
        33360898,
        33360900,
    ]
    profiles = all_profiles(little, target)
    assert all([p.get(little[i], 0) for i in (18, 19)] == [1, 1] for p in profiles)
    assert [target[i] for i in (18, 19)] == [2, 0]
    verify_probes(records["1"], old["1"], profiles)
    verify_probes(records["202"], old["202"], [q])
    print(
        "6,561 complete two-lane Level 1 profiles; 729 signatures on the twelve sites."
    )
    print(
        "Exactly 9 fit all 12; the two emitters and four actual catchers already select those same 9."
    )
    print(
        "From A’s zero-slope catcher, two paid branches transfer +1,+1 on Level 1 versus -1,0 on Level 202."
    )
    print(
        "Both complete AB and BA science prefixes reproduce. Stock and ready-door prices verify every gain."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
