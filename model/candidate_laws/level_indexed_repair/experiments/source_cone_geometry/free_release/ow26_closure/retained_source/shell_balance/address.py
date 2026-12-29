"""Independently calibrate, freeze forecasts, and acquire native exterior tests."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
LOCATE = run_path(str(HERE / "locate.py"))
CHART = LAB["RIG"]["chart"]
WORKING = LAB["RIG"]["working"]
LIMIT = 64


def archive(name, obj, record):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / name
    if record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


def predictions(width):
    rig = LAB["prepare"](width)
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    blank, _ = rig["source_bank"]([])
    inside = set(sum(rig["groups"][:-1], []))
    tape = {}
    measured = {}
    rosters = {}
    collectors = set()

    def who(k):
        return 2 * mesh.names[k // 2] + int(k % 2)

    def bench(u):
        if u in measured:
            return measured[u]
        k = loc(u)
        evidence = {}
        for bid in (3, 4):
            indices = [k] * bid
            cp = reserve(blank, indices)
            advance_reserved(cp, indices, limit=0)
            while cp.debit[k] == blank.debit[k]:
                cp.advance(limit=1)
            delta = cp.credit + cp.debit - blank.credit - blank.debit
            words = {}
            for j in np.flatnonzero(delta):
                h = who(j)
                rosters[str(h)] = dict(
                    doors=CHART(h),
                    incoming=[who(p) for p in mesh.priority[j] if p >= 0],
                )
                words[str(h)] = (
                    cp.words(j)[int(blank.credit[j] + blank.debit[j]) :].tobytes().hex()
                )
            outgoing = bytes.fromhex(words[str(u)])
            assert all(w % 8 < 3 for w in outgoing)
            order = [CHART(u)[w % 8] for w in outgoing]
            for peer in order:
                if WORKING(202, peer // 2):
                    assert len(bytes.fromhex(words[str(peer)])) == 1
                else:
                    collectors.add(peer)
            evidence[str(bid)] = words
            if bid == 3:
                resident = len(order) == 3
        assert len(set(order)) == 3
        measured[u] = (resident, order)
        tape[str(u)] = evidence
        return measured[u]

    codes = {}
    candidates = [key for key in rig["sources"] if key != "paid"]
    for caller in rig["groups"][-1]:
        codes[str(caller)] = {
            key: LOCATE["forecast"](
                caller,
                set(rig["sources"][key]),
                inside,
                bench,
                lambda h: not WORKING(202, h // 2),
                LIMIT,
            )
            for key in candidates
        }
    selected, unresolved = LOCATE["signatures"](codes, sorted(candidates))
    return dict(
        calibration=tape,
        rosters=rosters,
        selected=selected,
        codes=codes,
        collectors=sorted(collectors),
        unresolved=unresolved,
    )


def measure(width, selected):
    rig = LAB["prepare"](width)
    from continuation import advance_reserved, reserve

    fringe = rig["groups"][-1]
    result = {}
    for key, grants in rig["sources"].items():
        start, _ = rig["source_bank"](grants)
        shots = []
        for caller, count in selected:
            k = rig["loc"](caller)
            bank = reserve(start, [k] * count)
            pulses = []
            for _ in range(count):
                offsets = bank.debit + bank.credit
                advance_reserved(bank, [k])
                assert bank.settled
                words = {}
                for u in fringe:
                    j = rig["loc"](u)
                    raw = bank.words(j)[int(offsets[j]) :].tobytes().hex()
                    if raw:
                        words[str(u)] = raw
                pulses.append(words)
            shots.append(
                dict(
                    pulses=pulses,
                    collected=int(bank.stock[bank.a.sink] - start.stock[bank.a.sink]),
                )
            )
        result[key] = shots
    return result


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("stage", choices=("forecast", "observe"))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if args.stage == "forecast":
        pred = predictions(14)
        assert pred == predictions(18)
        archive("forecast.json.gz", pred, args.record)
        print(
            "Selected (exterior home, grants):",
            pred["selected"],
            "Unresolved pairs:",
            pred["unresolved"],
        )
    else:
        pred = json.loads(gzip.decompress((HERE / "forecast.json.gz").read_bytes()))
        results = measure(14, pred["selected"])
        assert results == measure(18, pred["selected"])
        archive("address.json.gz", results, args.record)
        print("Reproduced exterior books for all nine source preparations.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
