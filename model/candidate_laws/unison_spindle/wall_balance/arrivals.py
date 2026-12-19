"""Check the complete named inbox at every station against its own final seal."""

import json
from pathlib import Path

from ...chime import delivery
from ...unison import observer, versions
from .. import centred_order, trial_booking
from ..dipole_clock import radius
from . import power


def all_homes(folder: Path, row):
    if {f: trial_booking.digest(folder / f) for f in trial_booking.FILES} != row[
        "files"
    ]:
        raise ValueError("wrong files")
    log, tape, book = centred_order.open_history("spindle", folder)
    packets = list(observer.packets(log, tape, book))
    result = []
    # unpack sorts by home before reading anything. Verify identical inputs
    # by object identity in each inbox, including every analog payload.
    for who in range(len(packets)):
        inbox, routes = delivery.receive(log, packets, who)
        if who == 0:
            info, _, _, digest = observer.unpack(inbox, corner_bundle=True)
            if digest != row["receipts"][0]["active_sha256"] or "seed" in info:
                raise ValueError("different comparison")
            reference = sorted(inbox, key=lambda p: p["home"])
        if len(inbox) != 320 or any(
            x is not y
            for x, y in zip(
                sorted(inbox, key=lambda p: p["home"]), reference, strict=True
            )
        ):
            raise ValueError("incomplete received data")
        T = info["passes"]
        first = routes[0]
        seal = T + routes[-1][1] + 1
        if seal != book["seal"][who] or first != [who, 0, None]:
            raise ValueError("wrong arrival label")
        hand = book["hand"][seal - 1, who]
        versions.check_seal(
            routes,
            T,
            who,
            book["active_root"][who],
            digest,
            hand,
            book["local_root"][who],
        )
        result.append(seal)
    return dict(active=digest, stop=T, seals=result)


def run():
    out = {}
    for group, pin in power.PINS.items():
        base = (
            power.HERE / "fresh" / "spindle"
            if group == "fresh"
            else radius.HERE / group
        )
        rows = power.manifest(base, pin)
        for key, row in rows.items():
            data = out[key] = all_homes(base / "records" / key, row)
            print(key, data["stop"], len(data["seals"]), flush=True)
    return dict(pins=power.PINS, cases=out)


if __name__ == "__main__":
    (power.HERE / "arrivals.json").write_text(json.dumps(run(), indent=1) + "\n")
