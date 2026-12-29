"""Price seven payable jobs on fresh copies after a completed angular exposure."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BENCH = runpy.run_path(str(HERE.parent / "angular_aperture/work/acquire.py"))
ENERGY = runpy.run_path(str(HERE.parent / "flight_field_energy/acquire.py"))
peers, words = BENCH["peers"], BENCH["words"]
SHUTTERS = BENCH["SHUTTERS"]
METERS = (*SHUTTERS, 160)


def shot(width, sector, turn, opening, source):
    mesh, loc, stock, hand = BENCH["base"](width, sector, turn)
    stock[loc(160)] = 0
    for u in SHUTTERS:
        stock[loc(u)] = int(opening == "open")
    # Preserve all three physical doors, including the orientation of the
    # independent closing payer in the original exposure.
    _, _, clock, _ = BENCH["collector"]()
    hand[loc(clock)] = peers(clock).index(160)
    if source == "flight":
        stock[loc(1940)] += 1
    bank = BENCH["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    assert bank.settled
    active = words(bank)
    if source == "direct":
        assert not active
        target = loc(160 if opening == "open" else SHUTTERS[sector])
        bank = BENCH["reserve"](bank, [target])
        BENCH["advance_reserved"](bank, [target], limit=0)
        assert int(bank.stock[target]) == 1
    return {
        "science": active,
        "jobs": {u: ENERGY["price"](bank, loc, u) for u in METERS},
    }


def acquire(width):
    trials = {}
    sites = set(METERS)
    for sector in range(6):
        for turn in (1, -1):
            for opening in ("closed", "open"):
                for source in ("dark", "flight", "direct"):
                    rec = shot(width, sector, turn, opening, source)
                    trials[f"{sector}/{turn}/{opening}/{source}"] = rec
                    sites.update(map(int, rec["science"]))
                    for attempts in rec["jobs"].values():
                        for _, ticket in attempts:
                            sites.update(map(int, ticket))
    return {
        "shutters": SHUTTERS,
        "roster": {u: peers(u) for u in sorted(sites)},
        "trials": trials,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(15)
    assert data == acquire(16)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "jobs.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("The 72 seven-task exposures agree on physical collars 15 and 16.")
