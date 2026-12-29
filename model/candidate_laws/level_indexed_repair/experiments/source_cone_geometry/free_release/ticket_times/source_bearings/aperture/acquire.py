"""Calibrate the registered outer doors, then release marked/unmarked single jobs."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))
DET = run_path(str(SOURCE["DETECT"] / "acquire.py"))
load = SOURCE["load"]


def capture(width, supplementary=None):
    from engine import Settlement

    lab = DET["LAB"]
    rig = lab["RIG"]["prepare"](width)
    loc = rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for u, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(u)] = (int(hand[loc(u)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    detector = load(SOURCE["DETECT"] / "books.json.gz")
    carrier = SOURCE["RIG"]["CARRIER"]
    roster = dict(detector["roster"])
    drains = set()
    shoot = lab["instrument"](rig, roster, drains)
    apertures = [(b, 30, 27, 29), (c, 2, b, 7)]
    for target, middle, *flanks in apertures:
        assert set(roster[str(middle)]["incoming"]) == {target, *flanks}
    seen = {u for row in apertures for u in row}
    rows = {}
    for arm, guide in SOURCE["ARMS"]:
        donor = carrier["rows"][arm]["donor"]
        opened, _ = shoot(base, donor, 0 if arm == "blank" else 3, {})
        prior = detector["rows"][arm]["trials"][str(guide) if guide else "None"]
        bank, guidebook = shoot(opened, guide or 20, int(bool(guide)), {})
        assert guidebook == prior["guide"]
        if supplementary is not None:
            rows[f"{arm}/{guide}"] = supplementary(rig, bank, shoot, apertures)
            continue
        before = {
            str(h): [
                int(values[loc(h)])
                for values in (bank.hand, bank.stock, bank.credit, bank.debit)
            ]
            for h in seen
        }
        prices = SOURCE["D"]["prices"](prior["before"], [b, c], roster)
        flights = {}
        for caller in (20, 29):
            _, plain = shoot(bank, caller, 1, {})

            def ports(words):
                return {k: [x % 8 for x in bytes.fromhex(q)] for k, q in words.items()}

            assert ports(plain["words"]) == ports(
                prior["probes"][str(caller)]["signal"]["words"]
            )
            flights[str(caller)] = {"plain": plain}
        panels = {}
        for (target, middle, left, right), bid in zip(apertures, prices, strict=True):
            calibrations = {}
            for flank in (left, right):
                _, calibrations[str(flank)] = shoot(bank, flank, 4, {flank: 16})
            for caller in (20, 29):
                marked = {}
                for mode, bits in (("normal", (1, 2)), ("exchanged", (2, 1))):
                    tags = {left: bits[0], right: bits[1]}
                    tags[caller] = tags.get(caller, 0) | 16
                    _, result = shoot(bank, caller, 1, tags)
                    assert ports(result["words"]) == ports(
                        flights[str(caller)]["plain"]["words"]
                    )
                    marked[mode] = result
                flights[str(caller)][str(target)] = marked
            reverse = {}
            for amount in sorted({1, bid}):
                _, reverse[str(amount)] = shoot(bank, target, amount, {target: 16})
            panels[str(target)] = dict(
                middle=middle,
                flanks=[left, right],
                cal=calibrations,
                reverse=reverse,
                bid=bid,
            )
        rows[f"{arm}/{guide}"] = dict(local=before, flights=flights, panels=panels)
    return dict(rows=rows, homes=[b, c], roster=roster, drains=sorted(drains))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = capture(14)
    assert data == capture(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
    print(
        "Both collars reproduce every calibration, source, unmarked flight, exchanged pilot labels and reverse launch."
    )
