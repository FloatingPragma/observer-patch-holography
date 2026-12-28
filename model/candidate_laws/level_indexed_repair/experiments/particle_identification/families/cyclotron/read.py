"""Recover the ring current, signed admission and both moving work surpluses."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "joint/recurring_charge"
lab = runpy.run_path(str(PRIOR / "read.py"))
read_books, signed = lab["read_books"], lab["signed"]
ring = (32670721, 33358336, 33363969, 33360896, 32674305, 32676864)
field, target = ring[1], ring[4]
catch, injector, merge, fresh = 33358343, 32674310, 32674309, 32674307
plus, minus, park = 32674332, 33360898, 32670725


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def local_frames(frames, roster):
    result = defaultdict(list)
    for f in frames:
        local, _ = read_books(f, roster)
        for u, journal in local.items():
            result[u].extend(journal)
    return dict(result)


def path(frames, roster, nodes):
    assert len(frames) == max(0, len(nodes) - 1)
    for f, u, v in zip(frames, nodes, nodes[1:]):
        assert read_books(f, roster)[1] == {(u, v, 0): 1}


def balances(panel, roster):
    result = {}
    for key, record in panel.items():
        site = int(key)
        local, paid = read_books(record["words"], roster)
        n = record["free"] + 1
        assert len(local[site]) == n and sum(paid.values()) == n
        assert all(u == site for u, v, tag in paid)
        assert record["cost"] in (1, 2)
        result[site] = record["free"] + 2 - record["cost"]
    return result


def check(case, roster, q, offsets):
    sense, mode, donor, tag = (case[k] for k in ("sense", "mode", "donor", "marked"))
    delayed = mode == "late"
    lap = [ring[(1 + i * sense) % 6] for i in range(7)]
    path(case["lap"], roster, [] if mode == "sham" else lap)
    final = (
        [field, catch]
        if sense == 1
        else [ring[(1 + i) % 6] for i in range(7)] + [catch]
    )
    path(case["clearing"], roster, final if delayed else [])
    local, paid = read_books(case["admission"], roster)
    route = [donor, merge, injector, target] if donor is not None else []
    assert paid == Counter((u, v, int(tag)) for u, v in zip(route, route[1:]))
    if donor is not None:
        assert local[injector] == [("in", merge, int(tag)), ("out", target, int(tag))]

    before, after = [balances(case[k]["work"], roster) for k in ("before", "atRing")]
    assert before == {
        **dict.fromkeys((*ring, injector, merge, plus, minus), 1),
        field: 1 + int(not delayed),
        catch: int(delayed),
        fresh: 0,
    }
    assert after[target] == 1 + int(donor is not None)
    assert all(after[u] == before[u] for u in before if u != target)
    h0, h1 = [
        lab["assay"](case[k]["assay"], roster, offsets) for k in ("before", "atRing")
    ]
    # The only net stock gain is at target, or the parked neutral site in the blank.
    net = target if donor is not None else park
    changes = {u: signed(h1[u] - h0[u] + int(u == net) * q.get(u, 0)) for u in offsets}
    changes = {u: z for u, z in changes.items() if z}
    assert changes == ({donor: signed(q[donor])} if donor is not None else {})

    traces = {}
    if not delayed:
        traces["field"] = [field]
    if donor is not None:
        traces["probe"] = [target]
    for f in case["frames"]:
        _, batch = read_books(f, roster)
        moving = {s[-1]: s for s in traces.values() if s[-1] not in (catch, fresh)}
        assert len(moving) == sum(s[-1] not in (catch, fresh) for s in traces.values())
        assert all(n == 1 for n in batch.values())
        for u, v, mark in batch:
            # Each payer has precisely one available excess; a shared resident may relay it.
            moving.pop(u).append(v)
    if donor is None:
        if not delayed:
            assert traces["field"] == final
    else:
        via_field = [target, ring[5], ring[0], field, catch]
        via_input = [target, injector, fresh]
        assert traces["probe"] == (
            via_field if sense == -1 and not delayed else via_input
        )
        if not delayed:
            assert traces["field"] == (
                [field, catch] if sense == 1 else [field, ring[2], ring[3], *via_input]
            )
        recorded = local_frames(case["frames"], roster)
        assert recorded[injector] == [
            ("in", target, int(tag)),
            ("out", fresh, int(tag)),
        ]
        assert recorded[fresh] == [("in", injector, int(tag))]
        if not delayed:
            assert recorded[catch] == [("in", field, int(tag and sense == -1))]
    terminal = balances(case["terminalWork"], roster)
    assert terminal == {injector: 1, catch: 1, fresh: int(donor is not None)}
    return local_frames(case["frames"], roster)


def main():
    data, ref = load(HERE / "books.json.gz"), load(PRIOR / "books.json.gz")
    assert len(data) == 2
    for index, panel in enumerate(data):
        roster = panel["roster"]
        assert panel["priority"] == index
        q, offsets = lab["meter"](roster, ref["support"], ref["reporters"])
        assert len(offsets) == 85
        assert (q[plus], q[minus]) == (1, 2) and all(
            q.get(u, 0) == 0 for u in (injector, merge, target, park)
        )
        seen = {}
        for case in panel["shots"]:
            key = (case["mode"], case["sense"], case["donor"], case["marked"])
            assert key not in seen
            seen[key] = check(case, roster, q, offsets)
        assert len(seen) == 30
        for sense in (1, -1):
            for mode in ("live", "late", "sham"):
                for tag in (True, False):
                    assert seen[mode, sense, plus, tag] == seen[mode, sense, minus, tag]
                assert {
                    u: [(d, v, 0) for d, v, m in actions]
                    for u, actions in seen[mode, sense, plus, True].items()
                } == seen[mode, sense, plus, False]
            for donor, tag in (
                (plus, True),
                (minus, True),
                (plus, False),
                (minus, False),
                (None, False),
            ):
                assert (
                    seen["live", sense, donor, tag] == seen["sham", sense, donor, tag]
                )
                assert seen["late", 1, donor, tag] == seen["late", -1, donor, tag]
    print(
        "60 exposures. Opposite paid six-contact laps send the independent work probe to different catchers."
    )
    print(
        "The two 85-station signs remain at their original donors. Preset doors reproduce all fresh trajectories."
    )
    print(
        "After field clearance no current dependence remains. The injector receives the same return in all live probes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
