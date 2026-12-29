"""Stop the original illuminated double at a known disposal and intervene locally."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
W = runpy.run_path(str(HERE.parent / "acquire.py"))
TRIALS = (
    ("primary", 42, "A", 1301),
    ("held", 42, "A", 1301),
    ("primary", 2, "B", 1311),
)
DONORS = {1301: (1302, 1394), 1311: (1308, 1304)}
GATES = W["GATES"]
RELAY = 1299
STOPPER = 1302


def acquire(radius):
    cases = {}
    topology = {}
    for device, opening, rail, gate in TRIALS:
        for dose in (0, 2):
            bank, loc, near = W["starting"](radius, device, opening, rail, dose)

            def books(cp):
                out = W["LAB"]["words"](cp, loc, near)
                topology.update({k: near[int(k)] for k in out})
                return out

            before = books(bank)
            for stop in (0, 1, 2) if dose else (0,):
                if stop == 1:
                    while not bank.settled:
                        bank.advance(1)
                        s = bank.words(loc[gate])
                        if any(
                            int(word) < 3 and near[gate][int(word)] // 2 == 653
                            for word in s
                        ):
                            break
                    assert not bank.settled
                if stop == 2:
                    bank.advance()
                    assert bank.settled
                cut = books(bank)
                rec = sum(word >= 3 for word in bytes.fromhex(cut.get(str(gate), "")))
                assert rec == {0: 0, 1: 1, 2: 4}[stop]
                branches = {}
                for mode in ("park", "unfunded", "local") + (
                    ("pilot1", "pilot2", "pilot3") if stop == 0 else ()
                ):
                    left = (DONORS[gate] * 2)[rec:] if mode != "park" else ()
                    funds = (
                        {loc[u]: 3 * left.count(u) for u in set(left)}
                        if mode not in ("park", "unfunded")
                        else {}
                    )
                    fake = int(mode[-1]) if mode.startswith("pilot") else 0
                    if fake:
                        funds[loc[W["MIXER"]]] = 3 * fake
                    trial = W["reserve"](bank, funds)
                    if funds:
                        W["admit"](trial, funds, limit=0)
                    W["PAY"](trial, [loc[W["MIXER"]]] * (3 * fake))
                    pilot = books(trial)
                    paid = []
                    price_tests = []
                    for donor in left:
                        for attempt in range(3):
                            ok = W["MOUNT"](trial, loc[donor])
                            assert ok in (0, 8)
                            paid.append(ok)
                        i = loc[gate]
                        if (
                            trial.stock[i] >= 2
                            and near[gate][trial.hand[i]] // 2 == 653
                        ):
                            price_tests.append(
                                W["query"](
                                    trial, loc, near, gate, len(trial.words(i)) + 1
                                )
                            )
                        ok = W["MOUNT"](trial, i)
                        assert ok in (0, 8)
                        paid.append(ok)
                    scientific = books(trial)
                    close = {loc[u]: 3 for u in (1394, 1308)}
                    final = W["reserve"](trial, close)
                    W["admit"](final, close, limit=0)
                    for u in (1394, 1308):
                        W["PAY"](final, [loc[u]] * 3)
                    closed = books(final)
                    # End 1299's own reading with a locally recognizable sequence.
                    marker = W["fund"](final, loc[STOPPER], 12)
                    W["PAY"](marker, [loc[STOPPER]] * 12)
                    tail = books(marker)
                    stop_marker = {
                        u: w[len(closed.get(u, "")) :]
                        for u, w in tail.items()
                        if len(w) > len(closed.get(u, ""))
                    }
                    branches[mode] = dict(
                        attempts=paid,
                        pilot=pilot,
                        science=scientific,
                        closed=closed,
                        stopMarker=stop_marker,
                        prices=price_tests,
                    )
                key = f"{device}/{opening}/{rail}/{dose}/{stop}"
                cases[key] = dict(gate=gate, before=before, cut=cut, branches=branches)
    return dict(doors=topology, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    if not __debug__:
        p.error("Enable assertions.")
    args = p.parse_args()
    data = acquire(12)
    assert data == acquire(13)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    d = HERE / "books.json.gz"
    if args.record:
        with d.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(d.read_bytes()) == raw
    print("Reproduced all 54 closed provenance trials on both physical collars.")
