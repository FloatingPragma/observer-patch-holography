"""Repeat every additional transfer with the same two readers in both traversals."""

import gzip
import json
from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parents[1] / "listener_native.py"))
S = run_path(str(HERE.parents[1] / "source.py"))


def pairs(wait):
    outer = (25, 29, 31, 44, 50, 71)
    if wait:
        for a in (0, 5, 12, 27):
            for b in outer:
                yield a, b
                yield b, a
    else:
        yield from permutations(outer, 2)


def acquire(wait, turn=False):
    orders = {
        f"{h}-{a}-{b}": ((46, 14, h), (a, b, 1)) for h in (0, 1) for a, b in pairs(wait)
    }

    def run(reverse):
        return L["record"](
            reverse,
            False,
            readers=(46, 5),
            transfers=orders,
            arms=(S["A"], S["B"]),
            turn=(46,) if turn else (),
        )

    raw = run(False)
    assert len(raw) == 2 and all(len(d) == (96 if wait else 60) for d in raw.values())
    print("First traversal complete")
    assert raw == run(True)
    if turn:
        old = json.loads(gzip.decompress((HERE / "wait.json.gz").read_bytes()))
        for arm, series in raw.items():
            for label, trial in series.items():
                baseline = old[arm][label]
                assert (
                    baseline["loss"] == trial["loss"]
                    and baseline["extra"] == trial["extra"]
                )
                word = trial["words"]["46"]
                assert trial["words"] == {**baseline["words"], "46": word}
                series[label] = dict(word=word, front=trial["front"])
    return json.dumps(raw, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    wait = "--wait" in sys.argv
    if wait:
        sys.argv.remove("--wait")
    turn = "--turn" in sys.argv
    if turn:
        wait = True
        sys.argv.remove("--turn")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes once.")
    encoded = acquire(wait, turn)
    path = HERE / ("wait.json.gz" if wait else "returns.json.gz")
    if turn:
        path = HERE / "reverse.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print(192 if wait else 120, "openings agree in both traversals")
