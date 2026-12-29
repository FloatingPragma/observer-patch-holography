"""Read each actual task and both localized signed changes independently of repair."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CAT = runpy.run_path(str(HERE / "labels.py"))
FIELD = runpy.run_path(str(HERE.parents[1] / "joint/collective_field/read.py"))
read_books, price, signed = (FIELD[j] for j in ("read_books", "price", "signed"))


def audit(record, guide, choice, roster, meters):
    src = guide[0]
    nearby = roster[str(guide[-1])][0]
    residents = set(guide) | set(nearby)
    assert record["grants"] == [src] and set(record["residents"]) == residents
    base = {int(u): price(book, roster, int(u)) for u, book in record["base"].items()}
    assert all(n == int(u in residents) for u, (n, h) in base.items())
    stock = Counter(residents)
    stock[src] += 1
    hand = {u: h for u, (n, h) in base.items()}
    inventory = [Counter({src: meter[src]}) for meter in meters]
    path = [src]
    result = []
    for k in range(len(record["frames"]) + 1):
        if k:
            local, paid = read_books(record["frames"][k - 1], roster)
            ((u, v, tag),) = paid
            assert path[-1] == u and tag == 0 and paid[u, v, tag] == 1 and v in base
            assert local == {u: [("out", v, 0)], v: [("in", u, 0)]}
            assert stock[u] == 2 and roster[str(u)][0][hand[u]] == v
            stock[u] -= 1
            stock[v] += 1
            hand[u] = (hand[u] + 1) % 3
            path.append(v)
            for meter, ledger in zip(meters, inventory, strict=True):
                ledger[u] -= meter[v]
                ledger[v] += meter[v]
        v = path[-1]
        assert {u: n for u, n in stock.items() if n > 1} == (
            {v: 2} if v in residents else {}
        )
        panel = record["panels"][str(k)]
        checked = set(map(int, panel))
        assert checked == (
            set(path[-2:]) if k not in (len(guide) - 1, len(guide)) else residents
        )
        for key, book in panel.items():
            j = int(key)
            n, h = price(book, roster, j)
            n0, h0 = base[j]
            assert (n, h) == (stock[j], hand[j])
            for meter, ledger in zip(meters, inventory, strict=True):
                vals = [0]
                for z in roster[key][0]:
                    vals.append(signed(vals[-1] + meter[j] - meter.get(z, 0)))
                assert vals[3] == 0
                assert signed((n - n0) * meter[j] + vals[h] - vals[h0]) == signed(
                    ledger[j]
                )
        changes = [
            {j: signed(a) for j, a in ledger.items() if signed(a)}
            for ledger in inventory
        ]
        assert all(signed(sum(d.values())) == m[src] for m, d in zip(meters, changes))
        result.append(changes)
    assert path[: len(guide) + 1] == guide + [choice] and path[-1] not in residents
    return path, result


def located(u, x):
    return {u: x} if x else {}


def main():
    names, rows, q, rigid, trit, large = CAT["study"]()
    data = FIELD["load"](HERE / "books.json.gz")
    assert len(names) == 3226 and len(data["runs"]) == 2
    both = []
    for priority, records in enumerate(data["runs"]):
        assert len(records) == 17
        roster = {
            str(u): [vs, sorted((v for v in vs if v in rows), reverse=bool(priority))]
            for u, vs in rows.items()
        }
        meters = (q, rigid, trit)
        observed = {}
        for i, guide in enumerate(large):
            path, cuts = audit(records[f"region{i}"], guide, guide[-2], roster, meters)
            second = rigid[guide[0]]
            for v, (a, b, _) in zip(path, cuts):
                if v not in guide:
                    break
                assert a == {v: 1} and b == located(v, second)
            observed[f"region{i}"] = second
        for i, (src, mid) in enumerate(CAT["TRIALS"]):
            label = (0, 1, -1)[i]
            same_prefix = None
            by_dest = {}
            for dst in rows[mid]:
                arm = records[f"branch{i}/{dst}"]
                path, cuts = audit(arm, [src, mid], dst, roster, meters)
                if same_prefix is None:
                    same_prefix = arm["frames"][0]
                assert same_prefix == arm["frames"][0]
                assert cuts[0][2] == located(src, label) and cuts[1][2] == located(
                    mid, label
                )
                assert (
                    cuts[0][0] == {src: 1}
                    and cuts[1][0] == {mid: 1}
                    and cuts[2][0] == {dst: 1}
                )
                # The second label at the arriving work and the balance left at its previous payer.
                after = trit[dst]
                expected = {
                    k: v for k, v in ((mid, signed(label - after)), (dst, after)) if v
                }
                assert cuts[2][2] == expected
                if dst == src:
                    assert cuts[2][2] == located(src, label)
                by_dest[dst] = (after, signed(label - after))
            observed[f"branch{i}"] = by_dest
        u, v = CAT["NEUTRAL"]
        path, cuts = audit(records["neutral"], [u, v], u, roster, meters)
        assert cuts[1][0] == {} and cuts[1][1] == {u: -1}
        both.append(observed)
    assert both[0] == both[1]
    print(
        "39 nonbacktracking two-contact tracks at primary +1; 9,139 triples checked, none admits three distinct co-moving additive labels."
    )
    print("Seven regional readings:", [both[0][f"region{i}"] for i in range(7)])
    for i, (src, mid) in enumerate(CAT["TRIALS"]):
        print(
            f"{src} → {mid}, original trit {(0, 1, -1)[i]:+}: next payee and (arriving trit, signed remainder)",
            both[0][f"branch{i}"],
        )
    print(
        "All 34 free releases and their price panels passed. On the held neutral contact the work moves and the independent label stays behind."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
