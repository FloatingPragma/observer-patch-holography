"""Give the fork one reference grant on disposable copies before and after reflection."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "acquire.py"))
from engine import FIELDS, View, native  # noqa: E402


def capture():
    whole = FLIGHT["whole"]
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    panels = {}
    for lane in (0, 1):
        for length in (2, 3):
            for mode in ("hit", "preset", "local"):
                stages, pos = FLIGHT["shoot"](
                    lane, length, mode, "long", guide_cuts=True
                )
                key = f"{lane}/{length}/{mode}/long/0"
                row = archive[key]
                fork = row["path"][-1]
                i = pos[fork]
                for stage, bank in stages.items():
                    # On a locally granted trial the opening fork already has its
                    # scientific grant. It can buy the first job without our probe.
                    readings = []
                    for dose in (0, 1):
                        funding = {i: dose} if dose else {}
                        copy = whole.reserve(bank, funding)
                        whole.advance_reserved(copy, funding, limit=0)
                        view = View(*(getattr(copy, k).ctypes.data for k in FIELDS))
                        action = ctypes.c_int32(i)
                        status = native().mounted(
                            ctypes.byref(view),
                            copy.a.sink,
                            copy.a.bea,
                            copy.front.shape[1],
                            ctypes.addressof(action),
                            1,
                        )
                        assert status in (0, 8)
                        readings.append(
                            {
                                u: copy.words(pos[u])[
                                    int(bank.credit[pos[u]] + bank.debit[pos[u]]) :
                                ]
                                .tobytes()
                                .hex()
                                for u in (fork, *whole.chart(fork))
                            }
                        )
                    panels[f"{key}/{stage}"] = dict(
                        prefix=bank.words(i).tobytes().hex(),
                        priority={u: whole.priorities(u) for u in whole.chart(fork)},
                        clocks={u: int(bank.credit[pos[u]]) for u in whole.chart(fork)},
                        readings=readings,
                    )
    return panels


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "guide.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as fp:
            fp.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print("Replayed guide bids with and without one reference grant.")
