"""Replay the optical source with three incident ports and three signed target settings."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
RIG = runpy.run_path(str(HERE.parent / "mark_acquire.py"))
LAB, READ = RIG["LAB"], RIG["READ"]
A, B, C, T = RIG["A"], RIG["B"], RIG["CLOSE"], RIG["T"]
PEERS = LAB["peers"]
PORTS = (A, B, C)
THIRD = (32676874, 32676879, 32676876, 32676889, 32676894, 32676893, 32676882, C)
OUTSIDE = {j: PEERS(j)[(PEERS(j).index(T) + 1) % 3] for j in PORTS}
SITES = sorted({T, *PORTS, *OUTSIDE.values(), *THIRD})


def setup(width, turn, source, receiver, held, missed):
    quiet, ids = LAB["setup"](
        width,
        turn,
        {C: -1, B: 0, A: 1}[receiver],
        "miss" if missed else "flight",
        A if source == A else B,
    )
    h = quiet.hand.copy()
    guide = LAB["guide"]
    if source == A:
        rail = [*guide[: guide.index(LAB["SWITCH"]) + 1], A]
    elif source == B:
        rail = guide
    else:
        rail = guide[: guide.index(THIRD[0])] + list(THIRD)
    for u, v in zip(rail, rail[1:]):
        h[ids[u]] = PEERS(u).index(v)
    for u in PORTS:
        h[ids[u]] = (PEERS(u).index(T) + int(held and u != source)) % 3
    assert set(PORTS).intersection(rail) == {source} and T not in rail
    for u in SITES:
        assert all(quiet.near[ids[u], k] == ids[v] for k, v in enumerate(PEERS(u)))
    # Probe receipts must use the complete incoming order even on an outer diagnostic door.
    for v in {v for u in SITES for v in PEERS(u)}:
        assert tuple(int(j) for j in quiet.priority[ids[v]] if j >= 0) == tuple(
            ids[n] for n in READ["inbound"](v)
        )
    return replace(quiet, hand=h), ids, rail


def price(bank, ids, u):
    child = LAB["reserve"](bank, [ids[u]])
    tasks = []
    while (event := LAB["paid"](child, ids, u)) is not None:
        tasks.append(event)
        assert len(tasks) <= 4
    LAB["admit"](child, [ids[u]], limit=0)
    last = LAB["paid"](child, ids, u)
    assert last is not None
    return [tasks, last]


def one(bank, ids, u, v):
    before = int(bank.credit.sum()), int(bank.debit.sum())
    bank.advance(limit=1)
    assert (int(bank.credit.sum()), int(bank.debit.sum())) == (
        before[0] + 1,
        before[1] + 1,
    )
    return [int(bank.words(ids[u])[-1]), int(bank.words(ids[v])[-1])]


def take(width):
    prefixes, trials = {}, {}
    for turn in (1, -1):
        optical = READ["path_of"](
            LAB["archive"]["runs"][f"{turn}/flight"][0]["history"], 1940
        )
        for source in PORTS:
            for receiver in PORTS:
                for held in (False, True):
                    for arm in ("flight", "direct", "miss", "blank"):
                        mesh, ids, rail = setup(
                            width, turn, source, receiver, held, arm == "miss"
                        )
                        bank = LAB["SP"]["Settlement"](mesh).advance()
                        assert bank.settled and not bank.credit.any()

                        def panel():
                            return {u: price(bank, ids, u) for u in SITES}

                        out = {"opening": panel()}
                        if arm == "blank":
                            path = []
                        else:
                            start = source if arm == "direct" else 1940
                            grants = [ids[start]]
                            bank = LAB["reserve"](bank, grants)
                            LAB["admit"](bank, grants, limit=0)
                            path = (
                                [source, T]
                                if arm == "direct"
                                else optical[:-1] + rail + [T]
                            )
                            if arm == "miss":
                                path = path[: path.index(2011) + 1]
                                bank.advance()
                                assert bank.settled
                            else:
                                bank.advance(limit=len(path) - 1 + start % 2)
                        raw = RIG["serialize"](LAB["book"](bank), path)
                        key = f"{turn}/{source}/{arm}"
                        assert prefixes.setdefault(key, raw) == raw
                        if arm in ("direct", "flight"):
                            assert bank.credit[ids[T]] == 1 and bank.debit[ids[T]] == 0
                            out["incidence"] = panel()
                            out["payout"] = one(bank, ids, T, receiver)
                            out["before_reply"] = panel()
                            dest = (
                                OUTSIDE[receiver] if receiver == source or held else T
                            )
                            out["reply"] = one(bank, ids, receiver, dest)
                        out["final"] = panel()
                        out["target_book"] = bank.words(ids[T]).tobytes().hex()
                        out["receiver_book"] = bank.words(ids[receiver]).tobytes().hex()
                        trials[f"{turn}/{source}/{receiver}/{int(held)}/{arm}"] = out
    return dict(prefixes=prefixes, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    records = take(3)
    assert records == take(4)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        len(records["trials"]),
        "crossed optical, local and control runs repeat on both collars.",
    )
