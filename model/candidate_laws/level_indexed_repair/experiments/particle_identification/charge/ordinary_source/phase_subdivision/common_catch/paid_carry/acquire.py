"""Two opposite two-opportunity purchases after the ordinary Level 5 catch."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
T, S = 1574, 1573


def acquire(catch):
    previous = run_path(str(catch / "after_intake" / "acquire.py"))
    R, A = previous["R"], previous["A"]
    check = previous["CHECK"]
    from ports import (
        GATEWAYS,
        OPPOSITE,
        RINGS,
    )  # Registered with this same native opening.

    adjacency = np.array([[int(j in ring) for j in range(12)] for ring in RINGS])
    eye = np.eye(12)
    projector = (eye - eye[list(OPPOSITE)]) @ (eye + adjacency / np.sqrt(5)) / 4
    i, j = GATEWAYS[:2]
    assert np.allclose(projector @ projector, projector, rtol=0, atol=1e-12)
    assert j in RINGS[i] and OPPOSITE[i] not in RINGS[j]
    assert projector[i, i] == projector[j, j] == 0.25
    assert np.isclose(projector[i, j] / projector[i, i], 1 / np.sqrt(5))
    _, originals = check["load"]("triples")
    base = R["Settlement"](R["prepare"](5, placement=1, seed=87491, stock=4)).advance()
    assert base.settled and base.debit.sum() == 83561081
    neighbours = {u: list(map(int, base.near[u])) for u in (T, S)}
    roster = sorted({T, S}.union(*neighbours.values()))
    assert T in neighbours[S] and S in neighbours[T]
    assert not {0, base.a.bea, base.a.sink}.intersection(roster)
    result = dict(neighbours=neighbours, cases={})
    instructions = {"A": (T, S), "B": (S, T)}

    for donor in sum(check["TRIPLES"].values(), []):
        original = originals[donor]
        b = R["reserve"](base, {donor: 1, T: 80, S: 80})
        R["advance_reserved"](b, [donor], limit=original["through"])
        assert A["station"](b) == original["cut"]
        assert np.flatnonzero(b.stock[:-1] > 1).tolist() == [T]
        assert b.stock[T] == 2 and b.credit[T] == 2320 and b.debit[1571] == 2322
        b.stock[T] -= 1  # Hold the original at its receiving station during enrollment.
        view = R["View"](*(getattr(b, key).ctypes.data for key in R["FIELDS"]))
        codes = {u: np.array([u], dtype=np.int32) for u in (T, S)}
        grants = {u: np.array([-u - 1, 1], dtype=np.int32) for u in (T, S)}

        def command(seq):
            return R["native"]().mounted(
                ctypes.byref(view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                seq.ctypes.data,
                len(seq),
            )

        def issue(u):
            status = command(codes[u])
            if status == 8:
                return [u]
            assert status == 0
            out = int(b.words(u)[-1])
            v = neighbours[u][out % 8]
            inc = int(b.words(v)[-1])
            assert b.priority[v, inc % 8 - 3] == u and inc // 8 == out // 8
            return [u, v, out, inc, int(b.debit[u]), int(b.credit[v])]

        def purchase(payers, funding):
            u = payers[0]
            if funding == "capture":
                assert u == T
                b.stock[T] += 1
            elif funding == "grant":
                assert command(grants[u]) == 0
            else:
                assert funding == "held" and u == T
            entries = [issue(payer) for payer in payers]
            paid = [entry for entry in entries if len(entry) > 1]
            if funding == "held":
                assert not paid
            else:
                assert paid and b.stock[paid[-1][1]] == 2
                b.stock[paid[-1][1]] -= 1  # Put the terminal payout in its local tray.
            assert np.all(b.stock[roster] == 1)
            return entries

        # At this cut these are the only rows mounted() can change. No gate
        # pays either of the native front recorders. append() overwrites each
        # next tape word before read at its new debit/credit ordinal.
        row_fields = (
            "stock",
            "hand",
            "sent",
            "credit",
            "debit",
            "mask",
            "page",
            "known",
        )
        snapshots = {field: getattr(b, field)[roster].copy() for field in row_fields}
        case = result["cases"][donor] = dict(through=original["through"], trials={})
        menus = [
            (w, mode) for w in ("AB", "BA") for mode in ("capture", "held", "grant")
        ]
        if donor == 1838:
            menus += [(w, "grant") for w in ("A", "B", "AAA", "BBB", "A" * 9, "B" * 9)]
        for i in range(1, 4):
            for j in range(1, 4):
                for word, mode in menus:
                    for field, snapshot in snapshots.items():
                        getattr(b, field)[roster] = snapshot
                    prep = [purchase((u,), "grant")[0] for u in [T] * i + [S] * j]
                    first_a = True
                    stages = []
                    for gate in word:
                        funding = mode if gate == "A" and first_a else "grant"
                        stages.append(purchase(instructions[gate], funding))
                        if gate == "A":
                            first_a = False
                    readout = [purchase((u,), "grant")[0] for u in (T, S)]
                    case["trials"][f"{i}{j}/{word}/{mode}"] = dict(
                        prep=prep, stages=stages, readout=readout
                    )
        print(donor, len(case["trials"]), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--catch", type=Path, default=HERE.parent)
    args = parser.parse_args()
    assert __debug__
    raw = json.dumps(
        acquire(args.catch), sort_keys=True, separators=(",", ":")
    ).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
