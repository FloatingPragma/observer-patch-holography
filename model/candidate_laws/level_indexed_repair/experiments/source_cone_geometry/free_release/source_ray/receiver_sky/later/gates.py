"""Stop at the named receiver's first actual credit, including held guide widths."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
SOURCE = LAB["SOURCE"]
PANELS = (
    (4, 788043, 788132),
    (5, 788043, 788132),
    (7, 788132, 788157),
    (8, 788132, 788157),
)


def capture(width):
    from continuation import advance_reserved, reserve

    archived = LAB["OLD"][str(width)]
    addresses = {int(h) % 1000000: int(h) for h in archived["roster"]}
    b, c = archived["sources"]

    def expose(opening, pairs, loc, register, words, clock, bids):
        reports = {}
        for radius, es, rs in PANELS:
            e, r = addresses[es], addresses[rs]
            reach = {addresses[788058], addresses[788051]}
            for _ in range(radius):
                reach |= {
                    v for h in reach for v in register(h)["doors"] if v is not None
                }
            silent = sorted(h for h in reach - {b, c} if opening.stock[loc(h)] == 0)
            grants = [loc(h) for h in silent]
            quiet = reserve(opening, grants)
            advance_reserved(quiet, grants)
            original_bids = bids(opening)
            assert not words(opening, quiet) and bids(quiet) == original_bids
            assert all(quiet.stock[loc(h)] == 1 for h in reach - {b, c})
            assert (
                quiet.stock.max() >= 1 and not (quiet.stock[: quiet.a.sink] > 1).any()
            )
            row = reports[str(radius)] = {
                "emitter": e,
                "receiver": r,
                "grants": silent,
                "bids": original_bids,
                "settings": {},
            }
            for tag, dose in ((8, 1), (16, 1), (0, 1), (8, 0)):
                funds = [loc(e)] * dose
                bank = reserve(quiet, funds)
                assert not (bank.mask & 24).any()
                bank.mask[loc(e)] |= tag
                advance_reserved(bank, funds, limit=0)
                while clock(bank, r)[0] == clock(quiet, r)[0] and not bank.settled:
                    bank.advance(limit=1)
                science = words(quiet, bank)
                stations = {e, r, b, c} | set(map(int, science))
                prior = {str(h): bytes(quiet.words(loc(h))).hex() for h in stations}
                row["settings"][f"{tag}/{dose}"] = {
                    "science": science,
                    "prior": prior,
                    "closing_bids": bids(bank),
                    "emitter_clock": [clock(quiet, e), clock(bank, e)],
                    "receiver_clock": [clock(quiet, r), clock(bank, r)],
                }
        return reports

    return SOURCE["MOUNT"](width, continuation=expose, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions enabled.")
    raw = json.dumps(
        {str(w): capture(w) for w in (14, 18)}, sort_keys=True, separators=(",", ":")
    ).encode()
    archive = HERE / "gates.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    print(
        "Original, held, alternate-tag, unlabelled and withheld launches on both native collars checked."
    )
