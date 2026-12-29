"""Pay sixteen single-unit probes at Z before the two historical reporters act."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "acquire.py"))
COUNT = 16


def capture(width):
    rows = {}

    def survey(rig, cut, source, message, record):
        loc, homes, give = (rig[k] for k in ("loc", "homes", "give"))
        (z,) = (h for h in homes if str(h).endswith("364096"))
        w = rig["w"]
        writer = rig["panel"]["writers"][0]
        assert writer == 25 and cut.settled and not cut.remaining
        assert cut.credit[loc(z)] == 9 and cut.credit[loc(w)] == 1
        sites = [z, w, writer]

        def clocks(bank):
            return [int(bank.credit[loc(site)]) for site in sites]

        shots = {}
        final = {}
        for pilot in ("late", "early"):
            bank = cut

            def pay(site):
                nonlocal bank
                previous = bank
                bank = give(previous, [site])
                assert bank.settled and not bank.remaining
                return {"words": record(previous, bank), "clocks": clocks(bank)}

            start = clocks(bank)
            if pilot == "early":
                pulse = pay(writer)
            before = clocks(bank)
            launches = [pay(z) for _ in range(COUNT)]
            if pilot == "late":
                pulse = pay(writer)
            shots[pilot] = {
                "start": start,
                "before": before,
                "pilot": pulse,
                "launches": launches,
            }
            final[pilot] = bank
        # Finishing with the control grant reproduces the alternative's prices and issue counts.
        for field in ("stock", "hand", "sent", "credit", "debit"):
            assert np.array_equal(
                getattr(final["late"], field), getattr(final["early"], field)
            )
        rows[source + "/" + message] = shots

    registration = PREP["capture"](width, on_report=survey)
    booked = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        str(width)
    ]
    assert registration["shots"] == booked["shots"]
    return {"roster": registration["roster"], "w": registration["w"], "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(width): capture(width) for width in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced the emission and return books for 32 double exposures.")
