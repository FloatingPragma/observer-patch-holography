"""Match the initial flight and echo endpoints across preparation, then price both forks."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RAY = run_path(str(HERE.parents[1] / "source_ray/read.py"))
M = RAY["M"]
WORK = run_path(
    str(HERE.parent / "live_ruler/motors/radar_prices/equal_budget/read.py")
)["door_work"]


def endpoint_prefix(book, chart, home, peer, receive):
    address = str(home)
    for j, b in enumerate(bytes.fromhex(book.get(address, ""))):
        op = b % 8
        if (op >= 3) == receive and chart[address]["incoming" if receive else "doors"][
            op % 3
        ] == peer:
            return book[address][: (j + 1) * 2]
    return None


def measure(box, old):
    chart = box["roster"]
    c = box["sources"][1]
    arms = box["trials"]
    members = box["members"]
    source_set = set(map(str, box["sources"]))
    gross_ref = {}
    distances = {}
    radials = {}
    accepted = {}
    drains = set()
    for arm, trial in arms.items():
        archived = old["trials"][arm]
        assert (
            trial["formation"] == archived["formation"]
            and trial["opening_bids"] == archived["opening_bids"]
        )
        loading = {
            u
            for u, r in archived["continuation"]["loading_offers"].items()
            if len(r) == 2
        }
        assert len(loading) == 20
        assert loading == {
            u
            for u, r in old["trials"]["blank"]["continuation"]["loading_offers"].items()
            if len(r) == 2
        }
        for h, row in trial["continuation"].items():
            u = int(h)
            route = RAY["path"](u, row["cut"], chart)
            v, y, z = route[1], route[-2], route[-1]
            registered = archived["continuation"]["detections"][f"{h}/{y}"]
            assert (
                row["cut"] == registered["words"]
                and row["bids"] == registered["bids"] == trial["opening_bids"]
            )
            assert source_set.isdisjoint(row["cut"]) and not (
                {str(u), str(v)} & trial["formation"].keys()
            )
            expected = Counter(map(int, trial["continuation"]))
            expected[u] -= 1
            if arm != "C3":
                expected[box["donor"]] += 3
            if arm != "direct":
                expected[c] += 1
            assert +expected == Counter(
                {int(j): value for j, value in row["pad"].items()}
            )
            survey = row["survey"]
            base = WORK(trial["formation"]) + WORK(row["cut"])

            def enroll(key, book):
                drains.add(RAY["certify_column"](book, chart))
                gross = base + WORK(book)
                assert gross_ref.setdefault(key, gross) == gross
                return {j: book.get(j, "") for j in survey["local"]}

            priced = {
                "local": survey["local"],
                "blank": enroll("zero", survey["zero"]),
                "columns": {},
            }
            for n, cols in survey["columns"].items():
                priced["columns"][n] = {
                    j: enroll((n, j), book) for j, book in cols.items()
                }
            for n, ds in RAY["CAL"](priced, members, chart).items():
                assert distances.setdefault(n, ds) == ds
                radii = tuple(ds[c, i] for i in (u, v, y, z))
                radials[arm, u, n] = radii
                assert (radii[1] < radii[0]) == (u % 10**6 == 788132)
                assert (radii[3] < radii[2]) == ((arm == "C3") == (u % 10**6 == 788132))
            for k, shot in row["echoes"].items():
                book = shot["book"]
                RAY["certify_column"](book, chart)
                ends = tuple(
                    endpoint_prefix(book, chart, s, t, inc)
                    for s, t, inc in (
                        (u, v, False),
                        (v, u, True),
                        (v, u, False),
                        (u, v, True),
                    )
                )
                assert (
                    bool(ends[1]) == shot["heard"] and bool(ends[3]) == shot["returned"]
                )
                if k == "0/0":
                    assert not book and not any(ends)
                clean = (
                    source_set.isdisjoint(book)
                    and shot["bids"] == trial["opening_bids"]
                )
                if all(ends) and clean:
                    # Both legs are actual directed tickets, with a local wait at V.
                    assert int(ends[0][-2:], 16) // 8 == int(ends[1][-2:], 16) // 8
                    assert int(ends[2][-2:], 16) // 8 == int(ends[3][-2:], 16) // 8
                    assert len(ends[2]) > len(ends[1]) and len(ends[3]) > len(ends[0])
                    free = tuple(
                        endpoint_prefix(row["cut"], chart, s, t, i)
                        for s, t, i in ((u, v, False), (v, u, True))
                    )
                    assert ends[:2] == free
                    if k == "1/2":
                        at_u = bytes.fromhex(ends[3][len(ends[0]) :])
                        at_v = bytes.fromhex(ends[2][len(ends[1]) :])
                        assert sum(mark % 8 >= 3 for mark in at_u) == 1
                        assert all(mark % 8 < 3 for mark in at_v)
                    accepted[arm, u, k] = ends
    report = {}
    for u in map(int, arms["C3"]["continuation"]):
        budgets = arms["C3"]["continuation"][str(u)]["echoes"]
        hits = []
        for k in budgets:
            ends = [accepted.get((a, u, k)) for a in arms]
            if all(ends) and len(set(ends)) == 1:
                hits.append(k)
        report[u] = sorted(hits)
        for n in distances:
            a, b, d = [radials[k, u, n] for k in ("C3", "blank", "direct")]
            assert a[:3] == b[:3] == d[:3] and b == d
    return report, radials, drains


def main():
    old = M["load"](HERE.parents[1] / "source_ray/transparent.json.gz")
    for name in ("books", "held"):
        data = M["load"](HERE / (name + ".json.gz"))
        out = [measure(box, old[w]) for w, box in data.items()]
        assert out[0][0] == out[1][0]
        if name == "books":
            assert out[0][1] == out[1][1]
        else:
            print(
                "Held collar-dependent squared radii:",
                [
                    (
                        u % 10**6,
                        arm,
                        tuple(int(576 * x) for x in radii),
                        tuple(int(576 * x) for x in out[1][1][arm, u, n]),
                    )
                    for (arm, u, n), radii in out[0][1].items()
                    if radii != out[1][1][arm, u, n]
                ],
            )
        hits, radii, _ = out[0]
        for u, programmes in sorted(hits.items()):
            assert ("1/2" if name == "books" else "12/2") in programmes
            print(u % 10**6, "clean matched echoes", programmes)
            print(
                "formed / vacant radii (squared, times three times dose)",
                [
                    (
                        n,
                        [
                            tuple(int(3 * n * x) for x in radii[a, u, n])
                            for a in ("C3", "blank")
                        ],
                    )
                    for n in sorted({k[2] for k in radii})
                ],
            )
        print(
            "Range-purchase drain counts at the two widths",
            *(sorted(row[2]) for row in out),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
