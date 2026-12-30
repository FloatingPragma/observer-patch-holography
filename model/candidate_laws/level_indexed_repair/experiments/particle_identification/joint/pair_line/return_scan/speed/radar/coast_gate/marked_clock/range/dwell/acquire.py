"""Repeat the original X reflection with one source bit at J and the X bit withdrawn."""

from contextlib import contextmanager
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[1] / "acquire.py"))
BASE = M["BASE"]


@contextmanager
def x_without_ink(ids):
    drv = BASE["DRIVE"]
    native = drv["native"]
    backend = native().advance
    fork = BASE["FORK"]
    state = {}

    def fresh(parent):
        b = fork(parent)
        state.update(bank=b)
        return b

    def advance(*args):
        if not state.get("started"):
            b = state["bank"]
            assert int(b.mask[ids[M["X"]]]) == 2 and int(b.mask[ids[M["J"]]]) == 1
            b.mask[ids[M["X"]]] = 0
            state["started"] = True
        return backend(*args)

    BASE["FORK"] = fresh
    drv["native"] = lambda: SimpleNamespace(advance=advance)
    try:
        yield
        assert state["started"]
    finally:
        BASE["FORK"] = fork
        drv["native"] = native


def campaign(width):
    result = {}
    for sense in (-1, 1):
        opened, ids = BASE["cut"](width, sense, "mirror")
        with x_without_ink(ids):
            result[str(sense)] = M["shot"](opened, ids, "clock")
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    a = campaign(8)
    assert a == campaign(9)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "The optically weighed X returned the single-bit projectile on both senses and collars."
    )
