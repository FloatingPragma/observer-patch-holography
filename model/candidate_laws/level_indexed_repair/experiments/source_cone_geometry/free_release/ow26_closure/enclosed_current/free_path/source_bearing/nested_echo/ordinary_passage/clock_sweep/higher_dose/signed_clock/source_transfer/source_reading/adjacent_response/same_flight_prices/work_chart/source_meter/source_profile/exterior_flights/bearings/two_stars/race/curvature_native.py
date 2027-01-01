"""Extend the three paid paths to 302 pairs from the same settled openings."""

from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
A = run_path(str(HERE.parent / "acquire.py"))
OUT = HERE / "curvature.json.gz"
TAIL = HERE / "memory_tail.json.gz"


def acquire():
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    mesh = A["A"]["prepare"](202, seed=1477)
    result = {False: {}, True: {}}
    tails = {False: {}, True: {}}

    def continuation(source, label, reverse):
        old = trains[label]["train"]
        earlier = list(old["shots"])
        if label == F["LONG"]:
            earlier.extend(
                json.loads(decompress((HERE / "eighty.json.gz").read_bytes()))
            )
        bank = A["pair"](source, (7, 20) * 302, reverse)
        assert bank["opening18"] == old["opening18"]
        assert bank["shots"][: len(earlier)] == earlier
        assert bank["journal18"].startswith(old["journal18"])
        extra = bank["shots"][len(earlier) : 592]
        tails[reverse][label] = bank["shots"][592:]
        assert len(tails[reverse][label]) == 12
        homes = {int(k) for shot in extra for k in shot["books"]}
        more = {}
        for u in sorted(homes - set(map(int, prior[label]["roster"]))):
            more[u] = [
                [
                    int(v[u])
                    for v in (source.stock, source.hand, source.credit, source.debit)
                ],
                [mesh.near[u].tolist(), mesh.priority[u].tolist()],
            ]
        result[reverse][label] = dict(shots=extra, more=more)
        tail = tails[reverse][label]
        new = {int(k) for shot in tail for k in shot["books"]} - homes
        final = {}
        for u in sorted(new - set(map(int, prior[label]["roster"]))):
            final[u] = [
                [
                    int(v[u])
                    for v in (source.stock, source.hand, source.credit, source.debit)
                ],
                [mesh.near[u].tolist(), mesh.priority[u].tolist()],
            ]
        tails[reverse][label] = dict(shots=tail, more=final)
        print(
            label,
            reverse,
            len(extra),
            "new releases,",
            len(more),
            "additional homes",
            flush=True,
        )

    A["acquire"]({}, follow=continuation)
    assert result[True] == result[False] and len(result[False]) == 3
    assert tails[False] == tails[True]
    return tuple(
        json.dumps(t[False], sort_keys=True, separators=(",", ":")).encode()
        for t in (result, tails)
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Use assertions and no options.")
    raw, extra = acquire()
    assert decompress(OUT.read_bytes()) == raw
    assert decompress(TAIL.read_bytes()) == extra
    print("All three histories agree on both traversals.")
