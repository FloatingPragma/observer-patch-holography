"""Recover directed traffic from paid endpoint panels before consulting science tickets."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
PORTS, T = BASE["PORTS"], BASE["T"]
A, B, C = PORTS
SITES = (T, *PORTS)
work, peers = BASE["work"], BASE["peers"]


def measured(panel):
    """Each price records free issues to refusal, then the paid one-grant top-up."""
    book = work({str(u): panel[str(u)] for u in SITES})
    assert set(book) == set(SITES)
    return book


def split(total):
    for a in range(total + 1):
        for b in range(total - a + 1):
            yield Counter({A: a, B: b, C: total - a - b})


def solve(before, after, inputs):
    """For the measured T-plus-three-leaves domain, invert (3I−Aᵀ) z = residual."""
    counts = Counter()
    residual = {u: inputs[u] + before[u][0] - after[u][0] for u in SITES}
    for u in SITES:
        k = before[u][1]
        r = (after[u][1] - k) % 3
        for n in range(r):
            v = peers(u)[(k + n) % 3]
            counts[u, v] += 1
            residual[u] -= 1
            if v in residual:
                residual[v] += 1
    z = {T: Fraction(3 * residual[T] + sum(residual[u] for u in PORTS), 6)}
    z.update({u: (residual[u] + z[T]) / 3 for u in PORTS})
    if any(n.denominator != 1 or n < 0 for n in z.values()):
        return None
    for u in SITES:
        for v in peers(u):
            counts[u, v] += int(z[u])
    return +counts


def original():
    data = BASE["load"](HERE.parent / "books.json.gz")
    physical = {}
    for key, raw in data["prefixes"].items():
        turn, station, arm = key.split("/")
        physical[key] = BASE["decode_prefix"](
            raw, int(station) if arm == "direct" else 1940
        )
    total = active = 0
    local_pairs = {}
    route_controls = {}
    for key, row in data["trials"].items():
        turn, station, output, held, arm = key.split("/")
        i, j = int(station), int(output)
        path = physical[f"{turn}/{station}/{arm}"]
        active_trial = arm in {"direct", "flight"}
        opening = measured(row["opening"])
        cuts = ("incidence", "before_reply", "final") if active_trial else ("final",)
        if active_trial:
            snapshots = tuple(
                tuple(measured(row[w])[u] for u in SITES)
                for w in ("opening", "incidence", "before_reply", "final")
            )
            assert route_controls.setdefault((turn, i, j, held), snapshots) == snapshots
            pair = (opening[T], measured(row["before_reply"])[T])
            assert local_pairs.setdefault(j, pair) == pair
            assert pair == ((1, peers(T).index(j)), (1, (peers(T).index(j) + 1) % 3))
        for cut in cuts:
            end = measured(row[cut])
            # Only the total input is used for this inference. Leave its
            # location, the interior science tickets and the output column blind.
            candidate = [
                (g, traffic)
                for g in split(int(active_trial))
                if (traffic := solve(opening, end, g)) is not None
            ]
            assert len(candidate) == 1
            grants, traffic = candidate[0]
            assert +grants == (Counter([i]) if active_trial else Counter())
            expected = Counter((u, v) for u, v in zip(path, path[1:]) if u in SITES)
            if arm == "flight":
                assert [
                    (u, v)
                    for u, v in zip(path, path[1:])
                    if u not in SITES and v in SITES
                ] == [(path[-3], i)]
            if active_trial and cut != "incidence":
                assert row["payout"] == BASE["ticket"](T, j)
                expected[T, j] += 1
            if active_trial and cut == "final":
                dest = peers(j)[row["reply"][0]]
                assert row["reply"] == BASE["ticket"](j, dest)
                expected[j, dest] += 1
            assert traffic == expected
            assert not active_trial or solve(opening, end, Counter()) is None
            total += 1
        active += active_trial
    assert (
        total == 288
        and active == 72
        and len(local_pairs) == 3
        and len(route_controls) == 36
    )
    return data


def followup(data):
    new = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    opening = measured(new["opening"])
    assert opening == measured(data["trials"][f"1/{A}/{A}/0/flight"]["incidence"])
    assert len(new["trials"]) == 22
    classes = defaultdict(set)
    failed_lineage = []
    ordered = []
    for row in new["trials"]:
        grants = Counter(row["grants"])
        terminal = measured(row["final"])
        inferred = solve(opening, terminal, grants)
        receipts = Counter()
        pages = {u: [] for u in SITES}
        for u, k, inc in row["receipts"]:
            v = peers(u)[k]
            assert [k, inc] == BASE["ticket"](u, v)
            receipts[u, v] += 1
            pages[u].append(k)
            if v in pages:
                pages[v].append(inc)
        assert inferred == receipts
        assert {str(u): bytes(w).hex() for u, w in pages.items()} == row["books"]
        if grants[T]:
            assert grants == Counter({T: 2}) and receipts == Counter(
                (T, u) for u in PORTS
            )
            assert all(opening[u][1] == terminal[u][1] for u in SITES)
            continue
        cost = grants.total()
        candidates = [g for g in split(cost) if solve(opening, terminal, g) is not None]
        key = tuple(terminal[u] for u in SITES)
        classes[cost].add(key)
        if max(grants.values(), default=0) == 3:
            assert len(candidates) == 3 and all(
                max(g.values()) == 3 for g in candidates
            )
            exits = sorted(v for u, v in receipts if v not in SITES)
            assert len(exits) == 2
            failed_lineage.append((key, tuple(exits)))
        else:
            assert len(candidates) == 1 and candidates[0] == grants
        if grants == Counter([B, C]):
            ordered.append((key, receipts, pages[T]))
    assert [len(classes[n]) for n in range(4)] == [1, 3, 6, 8]
    assert len(failed_lineage) == 3 and len({k for k, _ in failed_lineage}) == 1
    assert len({v for _, vs in failed_lineage for v in vs}) == 6
    a, b = ordered
    assert (
        a[:2] == b[:2] and len(a[2]) == 2 and a[2][0] != a[2][1] and a[2] == b[2][::-1]
    )
    print(
        "Endpoint classes at total inputs 0,1,2,3: 1,3,6,8. Three concentrated inputs share one class."
    )
    print(
        "Three hidden payouts at T reconstructed. Equal funding at B,C gave target receipts",
        a[2],
        "or",
        b[2],
        ".",
    )


def main():
    assert __debug__
    assert set(peers(T)) == set(PORTS)
    assert all(set(peers(u)) & set(SITES) == {T} for u in PORTS)
    followup(original())
    print(
        "All 288 optical/standards endpoint inversions match the withheld directed receipts."
    )


if __name__ == "__main__":
    main()
