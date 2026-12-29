"""Sample the native pages at the actual first contact of each registered detector."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
capture = run_path(str(HERE / "acquire.py"))["capture"]


def exposures(rig, bank, shoot, apertures):
    from continuation import reserve, advance_reserved

    loc, mesh = rig["loc"], rig["mesh"]
    assert not bank.mask.any() and not bank.page.any()
    rows = {}
    for target, middle, left, right in apertures:
        trials = {}
        for caller in sorted({20, 29, left, right}):
            for mode, inks in (("normal", (1, 2)), ("exchanged", (2, 1))):
                tags = {target: 8, middle: 4, left: inks[0], right: inks[1]}
                funds = [loc(caller)]
                s = reserve(bank, funds)
                for site, bit in tags.items():
                    s.mask[loc(site)] |= bit
                advance_reserved(s, funds, limit=0)
                after, trace = shoot(bank, caller, 1, tags)
                initial = int(bank.credit[loc(target)])
                captured = None
                while not s.settled:
                    s.advance(limit=1)
                    if captured is None and s.credit[loc(target)] > initial:
                        pages = []
                        for pos, encoded in enumerate(s.page[loc(target)]):
                            if encoded:
                                date, ref = divmod(int(encoded), 1 << 32)
                                writer = ref - 1
                                home = 2 * mesh.names[writer // 2] + writer % 2
                                pages.append([pos, home, date])
                        captured = [int(s.credit[loc(target)]), pages]
                assert s.fingerprint() == after.fingerprint()
                trials[f"{caller}/{mode}"] = dict(book=trace, first=captured)
        starts = {
            h: int(bank.credit[loc(int(h))])
            for row in trials.values()
            for h in row["book"]["words"]
        }
        rows[str(target)] = dict(starts=starts, trials=trials)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = capture(14, exposures)
    assert data == capture(18, exposures)
    f = HERE / "pages.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
    print("Both collars reproduce the detector's pages at its first receipt.")
