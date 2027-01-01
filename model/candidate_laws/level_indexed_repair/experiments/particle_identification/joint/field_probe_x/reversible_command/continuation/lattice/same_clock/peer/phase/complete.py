"""Choose a third instrument after installing exactly the same quiet sources."""

import ctypes
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "free_release" / "acquire.py"))
R = run_path(str(HERE.parent / "free_release" / "read.py"))
LAB = F["REG"]["RIG"]["LAB"]


def acquire(mount):
    _, ids = F["mesh"](*mount)
    chart, runs = R["archive"]()
    captured = {}
    for s in R["ALL"]:
        for h in range(3):
            # The device makes its choice after preparation, before any service.
            b = F["run"](*mount, s, h, (1, 1, 1, 1))
            assert b.progress.tolist() == [2, 2] and not b.credit.any()
            b = LAB["DRV"]["fork"](b)
            lab = LAB["Lab"](b, ids)
            for u, n in zip(F["CREW"], (1, 17, 2, 2), strict=True):
                lab.funds(u, n)
            assert not (b.debit.any() or b.credit.any() or b.known.any())
            assert np.array_equal(b.stock, F["opening"](*mount, s, h).stock)
            b.progress[1] = 0
            assert (
                lab.engine.advance(
                    ctypes.byref(lab.view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    mount[1] < 0,
                    -1,
                )
                == 0
            )
            assert b.settled
            result = F["capture"](b, captured)
            assert result == runs[str(h)]["".join(map(str, s))]
            books, marks, _ = result
            words = bytes.fromhex(books[str(F["W"])])
            assert R["decode"](words, marks, receipts=True) == s
    assert all(chart[int(u)] == contacts for u, contacts in captured.items())
    print(mount, "243 exact matches from quiet sources", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for mount in F["MOUNTS"]:
        acquire(mount)
