"""Check paired tickets, task prices and receipt clocks without running a settlement."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRACE = run_path(str(HERE.parent / "check.py"))["trace"]
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")


def load(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def price(book, rosters, home):
    cost, delta = book
    assert cost in (1, 2)
    path = TRACE(delta, rosters, home)
    assert len(path) == 1 and path[0][3] is not None
    u, issue, v, receipt = path[0]
    return cost, u, v, issue, receipt >> 3


def check_width(d, archive):
    rows, rosters, starts = d["rows"], d["rosters"], d["launches"]
    hubs, groups = d["hubs"], d["targets"]
    assert starts == [2 * h for h in archive["ring"]]
    assert hubs == [u + 2 for u in starts[:2]] and groups == [rosters[str(h)]["doors"] for h in hubs]
    assert len(set(sum(groups, []))) == 6
    assert set(rows) == {"blank/0", "paid/0", "paid/1", "direct/0", "direct/1"}
    normal = {}
    for key, row in rows.items():
        kind, i = key.split("/")
        i = int(i)
        hub = hubs[i]
        occupied = set() if kind == "blank" else set(groups[i])
        if kind == "paid":
            source = {int(h): bytes.fromhex(w) for h, w in row["source"].items()}
            assert set(source) == {hub, *occupied} and source[hub] == bytes([0, 1, 2])
            for v in occupied:
                assert len(source[v]) == 1
                receipt = source[v][0]
                assert 3 <= receipt <= 5 and rosters[str(v)]["incoming"][receipt - 3] == hub
        else:
            assert not row["source"]
        assert set(row["cases"]) == {"idle", "0", "1", "2", "3", "4"}
        for tag, r in row["cases"].items():
            if tag == "idle":
                assert not r["flight"]
                contacts = []
                held = occupied
            else:
                j = int(tag)
                frames = archive["trials"][f"1/{j}"]
                old = {h: "".join(frame.get(h, "") for frame in frames) for h in set().union(*frames)}
                original = TRACE(old, archive["rosters"], starts[j])
                contacts = TRACE(r["flight"], rosters, starts[j])
                assert len(original) == 21 and contacts[:21] == original
                assert [n for n, ticket in enumerate(contacts, 1) if ticket[2] == starts[j]] == [10, 20]
                end = starts[j] + 7
                assert contacts[20][2] == end and all(c[3] is not None for c in contacts)
                assert not any(c[2] in set(sum(groups, [])) for c in contacts[:20])
                if end in occupied:
                    assert len(contacts) == 24
                    assert [(u, v) for u, _, v, _ in contacts[21:]] == [
                        (end, hub), (hub, starts[j] + 25), (starts[j] + 25, starts[j] + 12)]
                else:
                    assert len(contacts) == 21
                held = occupied | {contacts[-1][2]}
            assert set(map(int, r["prices"])) == set(sum(groups, []))
            prices = [price(r["prices"][str(h)], rosters, h) for h in sum(groups, [])]
            assert [p[0] for p in prices] == [1 if h in held else 2 for h in sum(groups, [])]
            # Resolve local receipt slots to physical peers before comparing collar widths.
            normal[key, tag] = ([(u, v, w, got >> 3) for u, w, v, got in contacts], prices)
        journal = row["cases"]["0"]["local"]
        assert journal["0"] == rows["blank/0"]["cases"]["0"]["local"]["0"]
        assert [e["clock"]["credit"] for e in journal["0"]] == [0, 0, 1, 1, 2, 2]
        last = [e for e in journal["7"] if e["kind"] == "credit"][-1]
        assert last["peer"] == ["0", 0] and last["latestForeignCredit"] == 2
        assert last["clock"]["credit"] == (2 if key == "paid/0" else 1)
        assert (journal["7"][-1]["kind"] == "debit") == (7 in occupied)
    for j in (0, 1):
        for tag, paid in rows[f"paid/{j}"]["cases"].items():
            direct = rows[f"direct/{j}"]["cases"][tag]
            assert direct["flight"] == paid["flight"] and direct["prices"] == paid["prices"]
    return normal


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    assert data["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    archive = load(LAW / "experiments/particle_identification/families/pairs/flights.json.gz")["0"]
    assert set(data["collars"]) == {"1", "2"}
    assert check_width(data["collars"]["1"], archive) == check_width(data["collars"]["2"], archive)
    print("Both physical collars: 21 matching two-ended transfers, two returns, then 0 or 3 further transfers.")
    print("All six local task prices recover the held residents at clearance and after every flight.")
    print("Observer 0 has the identical full journal. On its ticket 7 reads credit 2 after paid loading, 1 after direct loading.")
