"""Compare native uneven trials to the forecast published in 9a2debc52d."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "uneven.py"))
OUT = HERE / "uneven.json.gz"
DIGEST = "20e2b152ef0fb9f64a959fd2a64b6e541d6481a198e2b2f066669d0174c58460"


def acquire(T):
    return list(
        T["acquire"](jobs=H["cases"](), orders=H["orders"], stop_at=H["stop_at"])
    )


def records(T):
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    if "--native" in sys.argv:
        assert acquire(T) == rows
    return rows


def measured(row):
    *case, log, raw, u, v, bills = row
    return [case, raw, u[0], v[0], sorted(log), bills]


def check(rows, expected, T):
    count = reports = stops = misses = 0
    for row, pred in zip(rows, expected, strict=True):
        actual = measured(row)
        assert actual == pred, row[:6]
        key, raw, x, y, log, bills = actual
        b = tuple(map(bytes.fromhex, raw))
        T["D"]["verify_log"](log, b, H["orders"](*key[1:]))
        assert T["D"]["P"]["G"]["REPORTS"](key[0], b) == [y, x]
        misses += actual[1:4] != H["forecast"](key, flight=3)[1:4]
        count += sum(map(len, b))
        reports += len(x) + len(y)
        stops += len(bills)
    print(
        len(rows),
        "settings",
        count,
        "entries",
        reports,
        "reports",
        stops,
        "stops",
        misses,
        "misses with triple flight",
    )
    assert misses == len(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    expected = H["predicted"]()
    T = run_path(str(HERE / "three_probes.py"))
    check(records(T), expected, T)
