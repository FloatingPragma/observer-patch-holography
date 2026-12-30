"""Stamp the returned signal at Z only after Z receives L's marked reply."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parents[2] / "acquire.py"))
MARKS = run_path(str(HERE.parents[2] / "read.py"))
load = MARKS["load"]


def shot(opening, vertices, dwell, stamp):
    from continuation import reserve

    bank, locate, records = opening
    hub, mirror, caller = [locate(h) for h in vertices[:3]]
    run = reserve(bank, [])
    run.mask[:] &= 24
    opening_credit = {h: int(bank.credit[h]) for h in (hub, mirror, caller)}
    mirror_due = None
    signed_at_hub = False
    while not run.settled:
        if int(run.credit[caller]) >= opening_credit[caller] + 9:
            run.mask[caller] |= 1
        if mirror_due is not None and int(run.credit[mirror]) >= mirror_due:
            run.mask[mirror] |= 2
        if stamp and signed_at_hub:
            run.mask[hub] |= 4
        before = {h: int(run.credit[h] + run.debit[h]) for h in (hub, mirror)}
        mirror_count = int(run.credit[mirror])
        run.advance(limit=1)
        for h in (hub, mirror):
            for byte in run.words(h)[before[h] :]:
                b = int(byte)
                if b % 8 < 3:
                    continue
                if h == mirror:
                    mirror_count += 1
                    if b // 8 & 1 and mirror_due is None:
                        mirror_due = mirror_count + dwell
                if h == hub and b // 8 & 2 and not signed_at_hub:
                    assert int(run.priority[hub][b % 8 - 3]) == mirror
                    signed_at_hub = True
    assert signed_at_hub
    return records(bank, run)


def check():
    native = load(HERE.parents[2] / "fresh.json.gz")
    archive = {}
    for name, opening in NATIVE["LAB"]["openings"]().items():
        if name not in ("01/10 EE", "11/00 EE"):
            continue
        hub, _, caller, _ = native["vertices"]
        for dwell in (0, 3):
            original = MARKS["words"](
                native["samples"][name][f"2/1/9/{dwell}"]["words"]
            )
            for armed in (False, True):
                book = shot(opening, native["vertices"], dwell, armed)
                pages = MARKS["words"](book)
                hide_stamp = bytes(b & ~32 for b in range(256))
                assert pages.keys() == original.keys()
                assert all(
                    p.translate(hide_stamp) == original[h].translate(hide_stamp)
                    for h, p in pages.items()
                )
                answers = [
                    MARKS["first"](pages[caller], bit, True, True) for bit in (2, 4)
                ]
                assert answers == [36, 36 if armed else None]
                if armed:
                    assert MARKS["first"](pages[hub], 4, False, True) is not None
                archive[f"{name}/{dwell}/{int(armed)}"] = book
    assert len(archive) == 8
    return json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions. The only recording option is --record.")
    raw = check()
    path = HERE / "relay.json.gz"
    if "--record" in sys.argv:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Z's stamp reached M with the same reply in both shutters and disappeared on withdrawal."
    )
