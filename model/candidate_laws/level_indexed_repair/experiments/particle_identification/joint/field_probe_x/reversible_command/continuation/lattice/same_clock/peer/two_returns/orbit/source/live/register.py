"""Change only the two observers who compare receipt counts."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "acquire.py"))
F = M["F"]
PAIRS = ((662829, 663006), (1727653, 1728332))


def registered(payee=False):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    records = json.loads(decompress((HERE / "shift.json.gz").read_bytes()))
    for (sites, q, g, chart, runs), pair in zip(records, PAIRS, strict=True):
        if payee:
            pair = (sites[5], sites[0 if q else 2])
        a, lookup = F["REG"]["register"](base, ids, readers=pair[::-1])
        marks = []
        for date, old in enumerate(runs, g):
            run, new = M["release"](a, lookup, sites, q, date, False)
            assert run["words"] == old["words"] and run["loss"] == old["loss"]
            assert new == chart
            marks.append(
                run["marks"][::-1]
            )  # report W first, hardware registers V first
        t = 75 if q else 140
        print(pair, t, [row[0][t - 1] for row in marks], flush=True)
        yield pair, marks


if __name__ == "__main__":
    payee = "--payee" in sys.argv
    if payee:
        sys.argv.remove("--payee")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates a new archive.")
    raw = json.dumps(list(registered(payee)), separators=(",", ":")).encode()
    path = HERE / ("payee.json.gz" if payee else "relay.json.gz")
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
