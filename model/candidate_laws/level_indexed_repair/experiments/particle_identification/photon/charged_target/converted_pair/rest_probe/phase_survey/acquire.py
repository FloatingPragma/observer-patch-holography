"""Read the paid peer-clock report delivered at the first outgoing contact from X."""

import argparse
import gzip
import json
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
HOLD = run_path(str(HERE.parent / "clock_hold.py"))
BASE, OPTICS = HOLD["BASE"], HOLD["OPTICS"]
LAB = BASE["LAB"]
X, R, L, D, B, T, F, FAR = (
    HOLD[key] for key in ("X", "R", "L", "D", "B", "T", "F", "FAR")
)
Settlement = LAB["SP"]["Settlement"]
BRIDGE = [32676879, 32676872, 32670737, 32670742, 32670739, 32670748, 32670725, R]


def mount_readers(mesh, ids, reporter, reference):
    """Move the reporter's whole home to the distinguished even slot, preserving its contacts."""
    first = ids[reporter]
    assert first % 2 == 0 and ids[reference] % 2 == 1
    indices = np.arange(mesh.sink + 1, dtype=np.int32)
    indices[[0, 1, first, first + 1]] = [first, first + 1, 0, 1]
    priority = mesh.priority[indices].copy()
    valid = priority >= 0
    priority[valid] = indices[priority[valid]]
    names = [mesh.names[k // 2] for k in indices[: mesh.sink : 2]]
    remapped = replace(
        mesh,
        names=names,
        bea=int(indices[ids[reference]]),
        sources=[int(indices[u]) for u in mesh.sources],
        near=indices[mesh.near[indices]],
        priority=priority,
        active=mesh.active[indices],
        stock=mesh.stock[indices],
        mask=mesh.mask[indices],
        hand=mesh.hand[indices],
    )
    return remapped, {u: int(indices[i]) for u, i in ids.items()}


def prepare(width, sense, reference):
    rest, old_ids = OPTICS["flight"](
        width, sense, "flight", X, assay=False, x_door=LAB["peers"](X).index(R)
    )
    mesh, ids, launches = OPTICS["DRIVE"]["mount"](width, sense, "flight", "V-first")
    hand, stock = rest.a.hand.copy(), mesh.stock.copy()
    for u in [*BRIDGE, L]:
        assert not rest.credit[old_ids[u]] and not rest.debit[old_ids[u]]
    stock[ids[R]] = 0
    for u, v in zip(BRIDGE, BRIDGE[1:]):
        hand[ids[u]] = LAB["peers"](u).index(v)
    hand[ids[L]] = LAB["peers"](L).index(X)
    mesh = replace(mesh, hand=hand, stock=stock)
    mesh, ids = mount_readers(mesh, ids, R, reference)
    assert not mesh.stock[ids[X]] and not mesh.mask.any()
    cold = Settlement(mesh).advance()
    flight = BASE["finish"](cold, ids, launches)
    assert all(
        np.array_equal(rest.words(i), flight.words(ids[u]))
        for u, i in old_ids.items()
        if rest.credit[i] or rest.debit[i]
    )
    assert int(flight.debit.sum()) == int(rest.debit.sum())
    stock, hands = mesh.stock.copy(), mesh.hand.copy()
    stock[ids[D]] = 0
    hands[ids[D]] = LAB["peers"](D).index(B)
    trap = Settlement(replace(mesh, stock=stock, hand=hands)).advance()
    blank = BASE["finish"](trap, ids, launches)
    assert int(flight.debit.sum()) == int(blank.debit.sum()) + 1
    assert np.array_equal(blank.hand, flight.hand)
    assert np.flatnonzero(flight.stock - blank.stock).tolist() == [ids[X]]
    assert flight.stock[ids[X]] == 1 and blank.stock[ids[X]] == 0
    for i in np.flatnonzero(flight.debit + flight.credit):
        f = flight.words(i)
        if i in (ids[D], ids[X]):
            f = f[:-1]
        assert np.array_equal(f, blank.words(i))
    return flight, blank, ids


def hold(rest, ids, lead, tail, kind):
    marker = BASE["finish"](rest, ids, [D])
    assert HOLD["path"](rest, marker, ids, D) == [D, B, F, 32676879]
    opening = int(marker.credit[ids[B]])
    paths = []
    bank = BASE["finish"](marker, ids, [BRIDGE[0]])
    assert HOLD["path"](marker, bank, ids, BRIDGE[0]) == BRIDGE
    assert bank.credit[0] == 1
    for step in range(1, 25):
        source = B if step <= lead else tail
        after = BASE["finish"](bank, ids, [source])
        route = HOLD["path"](bank, after, ids, source)
        if X in route:
            at = route.index(X)
            assert route[at - 2 : at + 1] == [B, D, X] and R not in route[:at]
            count = int(bank.credit[ids[B]]) + route[1:at].count(B)
            paths.append(route[: at + 1])
            if kind == "flight":
                assert route[at : at + 2] == [X, R]
                paths.append([X, R])
                issued = after
            else:
                assert route[-1] == X and after.stock[ids[X]] == 1
                issued = after
                if kind == "late_repeat":
                    for _ in range(6):
                        previous = issued
                        issued = BASE["finish"](previous, ids, [D])
                        late = HOLD["path"](previous, issued, ids, D)
                        if X in late:
                            at = late.index(X)
                            assert (
                                late[at - 1 : at + 2] == [D, X, R]
                                and R not in late[:at]
                            )
                            paths.append(late[: at + 2])
                            break
                        assert R not in late
                        paths.append(late)
                    else:
                        raise AssertionError("No second D payment")
                else:
                    donor = X if kind == "late_grant" else L
                    issued = BASE["finish"](after, ids, [donor])
                    onset = [X, R] if donor == X else [L, X, R]
                    assert (
                        HOLD["path"](after, issued, ids, donor)[: len(onset)] == onset
                    )
                    paths.append(onset)
            assert not rest.credit[0] and bank.credit[0] == 1 and issued.credit[0] >= 2
            readings = []
            for e in issued.journal(0):
                readings.append(e)
                if e["clock"]["credit"] == 2:
                    break
            assert [e["version"] for e in readings] == [0, 1, 2]
            prefixes = {
                str(u): rest.words(ids[u]).tobytes().hex() for u in (X, D, B, R)
            }
            cutoff = {}
            all_paths = [[D, B, F, BRIDGE[0]], BRIDGE, *paths]
            for u in (X, D, B, R):
                count_entries = sum(
                    1
                    for segment in all_paths
                    for a, b in zip(segment, segment[1:])
                    if u in (a, b)
                )
                end = len(rest.words(ids[u])) + count_entries
                cutoff[str(u)] = issued.words(ids[u])[:end].tobytes().hex()
            return dict(
                opening=opening,
                closing=count,
                paths=paths,
                receipt=readings,
                steps=step,
                catch=prefixes,
                cutoff=cutoff,
            )
        paths.append(route)
        assert R not in route
        bank = after
    raise AssertionError("No closing receipt")


def acquire(width):
    data = {}
    programs = [(n, T) for n in range(6)] + [(0, FAR)]
    rows = {}
    for sense in (1, -1):
        for reference in (B, X):
            optical, stopped, ids = prepare(width, sense, reference)
            names = {i: u for u, i in ids.items()}
            topology = {
                str(u): [
                    list(LAB["peers"](u)),
                    [names[i] for i in optical.a.priority[ids[u]]],
                ]
                for u in (X, D, B, R)
            }
            if "topology" not in data:
                data["topology"] = topology
            assert data["topology"] == topology
            for k, (lead, tail) in enumerate(programs):
                for kind in ("flight", "late_grant", "late_payment", "late_repeat"):
                    initial = optical if kind == "flight" else stopped
                    key = f"{sense}/{reference}/{k}/{kind}"
                    rows[key] = hold(initial, ids, lead, tail, kind)
    data["rows"] = rows
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    options = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    records = {str(width): acquire(width) for width in (3, 4)}
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "reports.json.gz"
    if options.record:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    print(
        f"Reacquired {len(records['3']['rows'])} paired-report trials on each of two optical collars."
    )
