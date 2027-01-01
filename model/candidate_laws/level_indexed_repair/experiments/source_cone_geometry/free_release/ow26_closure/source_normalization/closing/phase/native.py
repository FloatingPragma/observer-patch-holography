"""Read a second registered pair on the same three-site purchases."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "compare.py"))
C = P["C"]
U = 82631996098781074868989413504096379978550585370535152410581099409300723904538918228148651304964410605948901503127919788128
V = 165263992197562149737978827008192759957101170741070304821162198818601447809077836456297302609928821211897803006255839576131


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == P["DIGEST"]
    return json.loads(raw)


def route(fresh, roster, caller):
    rows = C["P"]["ledger"](fresh, roster)
    path = [caller]
    ptr = Counter()
    u = caller
    while ptr[u] < len(rows[u]):
        v = rows[u][ptr[u]]
        ptr[u] += 1
        path.append(v)
        u = v
    assert ptr.total() == sum(map(len, rows.values()))
    assert path[-2] == V and V not in path[:-2] and U not in path
    return path


def control(g2, roster):
    # No later payer is in the omitted prefix. The last home is also new.
    path = route(g2, roster, 2)
    cut = path[-16:]
    assert str(cut[0]).endswith("576139") and set(cut).isdisjoint(path[:-16])
    fresh = {str(k): g2[str(k)] for k in cut}
    # The first payment at the new start was a receipt in the full path.
    head = str(cut[0])
    assert int(fresh[head][:2], 16) >= 3
    fresh[head] = fresh[head][2:]
    assert route(fresh, roster, cut[0]) == cut
    return cut[0], fresh


def acquire(viewer=V, visit=None):
    import numpy as np

    lab = run_path(str(C["HERE"].parent / "acquire.py"))["SHELL"]
    root = next(p for p in lab["HERE"].parents if p.name == "experiments")
    swap = run_path(str(root / "collective_current/two_remaining/nearby.py"))["swap"]
    from continuation import advance_reserved, reserve
    from engine import Settlement

    copies = archive()
    _, left, right = P["construction"]()
    out = {}
    for width in (14, 18):
        rig = lab["prepare"](width)
        at = rig["loc"]
        mesh, ix = swap(rig["mesh"], at(U), at(viewer))

        def loc(u):
            return int(ix[at(u)])

        assert loc(U) == 0 and loc(viewer) == mesh.bea

        def trial(start, grants, reverse, expected):
            ids = [loc(u) for u in grants]
            result = reserve(start, ids)
            advance_reserved(result, ids, reverse=reverse)
            assert result.settled and result.stock[mesh.sink] == 0
            before = start.credit + start.debit
            after = result.credit + result.debit
            changed = np.flatnonzero(before != after)
            assert set(changed) == {loc(int(u)) for u in expected}
            for name, entry in expected.items():
                k = loc(int(name))
                assert (
                    result.words(k)[int(before[k]) : int(after[k])].tobytes().hex()
                    == entry
                )
            return result

        def front(record):
            return [
                record.front[i, : int(record.credit[loc(u)])].tolist()
                for i, u in enumerate((U, viewer))
            ]

        for reverse in (False, True):
            origin = Settlement(mesh).advance(reverse=reverse)
            assert origin.settled and not origin.debit.any() and not origin.credit.any()
            prime = trial(origin, rig["previous"]["hubs"], reverse, {})
            for arm, order in (("paid", left), ("blank", right)):
                old = C["PANEL"]["cases"][arm]["formation"]
                load = trial(prime, [2] * 3 if arm == "paid" else [], reverse, old)
                start = trial(load, rig["infill"], reverse, {})
                earlier, g2, g25 = copies[str(width)]["cases"][arm]
                done = trial(start, sorted(order.elements()), reverse, earlier)
                if visit is not None:
                    visit(arm, done, mesh, loc, reverse)
                base = front(done)
                marks = [base]
                for caller, expected in (
                    (2, g2),
                    (25, g25),
                    control(g2, copies[str(width)]["roster"]),
                ):
                    fresh = front(trial(done, [caller], reverse, expected))
                    marks.append(
                        [a[len(b) :] for a, b in zip(fresh, base, strict=True)]
                    )
                assert out.setdefault(arm, marks) == marks
    return out


def check():
    marks = json.loads((HERE / "marks.json").read_text())
    if sys.argv[1:]:
        assert acquire() == marks
    parent = archive()
    assert parent["14"] == parent["18"]
    data = parent["14"]
    roster = data["roster"]
    for arm, expected in (("paid", 103), ("blank", 102)):
        early, g2, g25 = data["cases"][arm]
        head, short = control(g2, roster)
        assert early[str(V)] == "040500"
        before = marks[arm][0]
        assert before == [[0] * 105, [94, 97]]
        prep = C["PANEL"]["cases"][arm]["formation"]
        words = {
            k: prep.get(k, "") + early.get(k, "") for k in prep.keys() | early.keys()
        }
        last = {}
        assert P["witness"](roster, words, (U, V), last) == before
        assert last[8] == expected and last[V] == 97 and last[U] == 105
        for i, (caller, tickets, n, target) in enumerate(
            ((2, g2, 100, expected), (25, g25, 99, expected), (head, short, 15, 100)), 1
        ):
            assert tickets[str(V)] == "0401" and str(U) not in tickets
            path = route(tickets, roster, caller)
            assert len(path) == n + 1
            # With U silent, the prefix maximum is the mark delivered to V.
            assert max(last.get(k, 0) for k in path[:-1]) == target
            if i < 3:
                first = path.index(8)
                assert (
                    first == 5 - i and max(last.get(k, 0) for k in path[:first]) == 100
                )
            fresh = marks[arm][i]
            assert fresh == [[], [target]]
            joined = {
                k: words.get(k, "") + tickets.get(k, "")
                for k in words.keys() | tickets.keys()
            }
            assert P["witness"](roster, joined, (U, V)) == [
                a + b for a, b in zip(before, fresh, strict=True)
            ]
    print(
        "V sees 94 then 97, then 103 or 102. On the 15-payment control V sees 100 on both."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native registration.")
    check()
