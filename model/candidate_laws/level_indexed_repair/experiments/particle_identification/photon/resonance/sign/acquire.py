"""Acquire three optical shutters, committing both reference bounds before opening ET."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE.parent / "acquire.py"))
check = runpy.run_path(str(HERE / "read.py"))
LEVELS = check["LEVELS"]


def shoot(radius, step, source, shutter):
    start, loc = lab["prepare"](radius, source)
    capture = lab["BENCH"]["words"](start)
    active = source != "blank"
    selected = {check["POSITIONS"][s] for s in shutter if s in check["POSITIONS"]}
    extra = [417 if n in selected else 167 for n in range(int(active), 20)]
    funds = extra * 3
    if active:
        for parked in (1943, 1992):
            assert not start.stock[loc(parked)] and str(parked) not in capture
            funds.append(parked)
    local = {loc(u): n for u, n in Counter(funds).items()}
    bank = lab["reserve"](start, {**local, loc(160): 4, loc(1606): 4})
    lab["advance_reserved"](bank, local, limit=0)
    for u in extra:
        lab["permit"](bank, [loc(u)] * 3)
    assert bank.credit[loc(160)] == 20
    z, n = lab["reading"](bank, loc(160), loc(417), step)
    assert len(selected) == n
    return dict(
        capture=capture,
        science=lab["BENCH"]["words"](bank),
        funding=funds,
        coherent=[lab["report"](bank, loc, abs(z) ** 2 > cut) for cut in LEVELS],
        reset=[lab["report"](bank, loc, n > cut) for cut in LEVELS],
    )


def run(radius, step):
    rows = {}
    roster = {}

    def take(shutter):
        for source in ("flight", "replacement") if "R" in shutter else ("blank",):
            row = shoot(radius, step, source, shutter)
            rows[f"{source}/{shutter}"] = row
            books = [row["science"], *row["coherent"], *row["reset"]]
            for journal in books:
                for site in journal:
                    roster.setdefault(site, list(lab["peers"](int(site))))

    for shutter in check["TRAIN"]:
        take(shutter)
    # Require both reference exposures' *native threshold orders* to certify the
    # 3.75 comparator before acquiring either of the remaining shutter settings.
    for source in ("flight", "replacement"):
        check["calibrate"](rows, roster, source)
    take("ET")
    take("RET")
    return dict(order=list(rows), rows=rows, roster=roster)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the archive.")
    step = lab["radial_step"]()[4]
    data = run(15, step)
    assert data == run(16, step)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both reference calibrations preceded the held shutters on both collars; 288 paid reports matched."
    )
