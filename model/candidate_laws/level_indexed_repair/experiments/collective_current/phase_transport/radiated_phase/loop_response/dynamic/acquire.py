"""Clock the two mirror outlets on copies of the original native crest."""

from copy import deepcopy
from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
RING = PARENT["RING"]
MOTORS = (62845, 63159)
OUT = (62834, 63152)
PILOTS = (RING[1], RING[5])
TICKS = 48
PAY = PARENT["PAY"]
ENGINE = PAY.__globals__


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def campaign(reverse, delay, arm, original, face, pulses):
    result = {}

    def on_intake(bank, watched, stage):
        if stage != "crest":
            return
        cp = deepcopy(bank)
        old = {u: len(cp.words(i)) for u, i in watched.items()}
        cp.advance(limit=1, reverse=reverse)
        arrival = {
            str(u): cp.words(i)[old[u] :].tobytes().hex() for u, i in watched.items()
        }
        expected = pulses[stage]["pass"]
        assert arrival == expected["arrivals"]
        assert [
            [int(cp.stock[watched[u]]), int(cp.hand[watched[u]])] for u in RING
        ] == expected["state"]
        addr = lambda i: int(2 * cp.a.names[int(i) // 2] + int(i) % 2)
        ids = {addr(i): i for i in range(cp.a.sink)}
        sites = (
            set(RING) | {addr(j) for u in RING for j in cp.near[ids[u]]} | set(MOTORS)
        )
        for u in MOTORS:
            sites.update(addr(j) for j in cp.near[ids[u]])
        drains = [[addr(j) for j in cp.near[ids[u]]] for u in MOTORS]
        assert set(drains[0]).isdisjoint(drains[1])
        assert not (set(RING) | set(MOTORS)).intersection(drains[0] + drains[1])
        assert all(v in paid for v, paid in zip(OUT, drains, strict=True))
        chart = {
            str(u): [[addr(j) for j in arr[ids[u]]] for arr in (cp.near, cp.priority)]
            for u in sites
        }
        start = {
            str(u): [
                int(cp.stock[ids[u]]),
                int(cp.hand[ids[u]]),
                int(cp.credit[ids[u]]),
                int(cp.debit[ids[u]]),
            ]
            for u in sites
        }
        before = {u: len(cp.words(ids[u])) for u in sites}

        def run(n, parity, kind="science"):
            b = deepcopy(cp)
            idx = {u: ids[u] for u in sites}
            view = ENGINE["View"](
                *(getattr(b, key).ctypes.data for key in ENGINE["FIELDS"])
            )
            engine = ENGINE["native"]()

            def jobs(i, k):
                if k:
                    script = (ctypes.c_int32 * k)(*([i] * k))
                    assert (
                        engine.mounted(
                            ctypes.byref(view),
                            b.a.sink,
                            b.a.bea,
                            b.front.shape[1],
                            ctypes.addressof(script),
                            k,
                        )
                        == 0
                    )

            setup = []
            if kind == "science":
                b.stock[idx[RING[0]]] += n
            elif kind == "pilot":
                # Prepare two isolated, direct, one-contact references. Retire every
                # preliminary payee's new receipt and all old excess on these two senders.
                for u, v in zip(PILOTS, OUT, strict=True):
                    i = idx[u]
                    excess = int(b.stock[i]) - 1
                    assert excess >= 0
                    b.stock[i] -= excess
                    b.stock[b.a.sink] += excess
                    station = []
                    while b.near[i, b.hand[i]] != idx[v]:
                        b.stock[i] += 1
                        j = int(b.near[i, b.hand[i]])
                        jobs(i, 1)
                        b.stock[j] -= 1
                        b.stock[b.a.sink] += 1
                        station.append(addr(j))
                    b.stock[i] += 1
                    setup.append([u, excess, station])
            launch = {u: len(b.words(idx[u])) for u in sites}
            for m in MOTORS:
                assert b.stock[idx[m]] >= 1
                b.stock[idx[m]] += 3 * TICKS
            for k in range(TICKS):
                for m, dests in zip(MOTORS, drains, strict=True):
                    jobs(idx[m], 3)
                    for v in dests:
                        b.stock[idx[v]] -= 1
                        b.stock[b.a.sink] += 1
                active = (parity + k) % 2
                if kind == "science":
                    for u in RING[active::2]:
                        i = idx[u]
                        jobs(i, min(3, max(int(b.stock[i]) - 1, 0)))
                elif kind == "pilot" and active == 1 and k < 2:
                    for u in PILOTS:
                        jobs(idx[u], 1)
            assert all(b.stock[idx[m]] == cp.stock[idx[m]] for m in MOTORS)
            if kind == "science":
                assert all(b.stock[idx[u]] <= 1 for u in RING)
            return dict(
                prep=setup,
                preparatory={
                    str(u): b.words(idx[u])[before[u] : launch[u]].tobytes().hex()
                    for u in sites
                },
                words={
                    str(u): b.words(idx[u])[launch[u] :].tobytes().hex() for u in sites
                },
                closing=[int(b.stock[idx[u]]) for u in RING],
            )

        runs = {str(p): {str(k): run(k, p) for k in range(40)} for p in (0, 1)}
        controls = {
            str(p): {kind: run(0, p, kind) for kind in ("pilot", "noScience")}
            for p in (0, 1)
        }
        result.update(
            chart=chart, start=start, arrival=arrival, runs=runs, controls=controls
        )

    check = PARENT["campaign"](reverse, delay, arm, original, on_intake)
    assert json.loads(json.dumps(check)) == face
    return result


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    root = HERE.parent
    books, pulses = [load(root / f) for f in ("books.json.gz", "pulses.json.gz")]
    initial = load(root.parent / "wider.json.gz")
    out = {}
    for k in ("202/44/0/0", "202/44/1/1"):
        r, d = map(int, k.split("/")[-2:])
        out[k] = {}
        for arm in ("blank", "both"):
            out[k][arm] = campaign(
                bool(r), d, arm, initial[k][arm], books[k][arm], pulses[k][arm]
            )
            print(k, arm, flush=True)
    archive = HERE / "books.json.gz"
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    main()
