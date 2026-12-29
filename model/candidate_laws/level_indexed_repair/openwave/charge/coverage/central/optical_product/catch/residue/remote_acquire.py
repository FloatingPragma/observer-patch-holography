"""A fourth observer with N held or paying on the three-listener optical cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SIDE = run_path(str(HERE.parent / "parity_acquire.py"))
EXP = SIDE["EXP"]
PROBE = run_path(str(EXP["OPT"] / "b_probe.py"))
SITES = {k: PROBE[k] for k in "TBDXN"}
MENU = [
    "",
    "B",
    "D",
    "X",
    "DDD",
    "B" * 8,
    "XXX",
    "DDDDDBBBBB",
    "XXXBBB",
    "D" * 8,
    "X" * 15 + "B" * 31,
    "D" * 46,
    "NNN",
]


def take(width, sense):
    cut, ids = EXP["prepare"](width, sense, "flight")
    assert len(cut.words(ids[PROBE["RECEIVER"]])) == 0
    data = dict(
        before=PROBE["bank_prices"](cut, ids),
        probes={
            str(warm): {
                word: PROBE["probes"](cut, ids, [SITES[c] for c in "T" * warm + word])
                for word in MENU
            }
            for warm in (0, 21)
        },
        side={
            mode: SIDE["survey"](
                cut, ids, held=mode == "held", menu=[k for k in MENU if "N" not in k]
            )
            for mode in ("held", "working")
        },
    )
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3, 1)
    for width, sense in ((4, -1), (3, -1), (4, 1)):
        print("Checking collar", width, "sense", sense, flush=True)
        assert data == take(width, sense)
    path = HERE / "remote.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched remote books on both collars and both optical circulations.")
