"""Buy a dated Y-to-O report immediately after Y receives its selected pilot mark."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parents[4] / "acquire.py"))


def acquire(width):
    panels = []

    def watch(stage, paths, origin, landmarks, loc, reg, words, clock):
        import continuation

        if origin != 15:
            return
        _, p, y, f, o = landmarks
        peers = (y, o, f, p)
        pilot = 3 + reg(y)["incoming"].index(f)
        rows = []
        panels.append(rows)
        reserve = continuation.reserve

        def equip(parent, grants):
            bank = reserve(parent, grants)
            if (
                parent is not stage
                or not isinstance(grants, dict)
                or grants.get(loc(y)) != 32
            ):
                return bank
            row = {}
            rows.append(row)
            advance = bank.advance
            count = 0

            def step(limit=-1, reverse=False):
                nonlocal count
                before = sum(clock(bank, y))
                out = advance(limit, reverse)
                for pos, b in enumerate(bank.words(loc(y))[before:], before + 1):
                    if int(b) % 8 != pilot:
                        continue
                    count += 1
                    if not 17 <= count <= 22:
                        continue
                    cut = {str(h): sum(clock(bank, h)) for h in peers}
                    reports = []
                    for n in (0, 4):
                        grant = {loc(y): n}
                        fork = reserve(bank, grant)
                        # All five payload bits identify the same report on both source preparations.
                        fork.mask[loc(y)] |= 31
                        continuation.advance_reserved(fork, grant, limit=0)
                        for _ in range(3):
                            if FLIGHT["NATIVE"]["PAY"](fork, loc(y)) is None:
                                break
                        reports.append(
                            {
                                str(h): fork.words(loc(h))[cut[str(h)] :]
                                .tobytes()
                                .hex()
                                for h in peers
                            }
                        )
                    row[str(count)] = dict(trigger=pos, cut=cut, reports=reports)
                return out

            bank.advance = step
            return bank

        with patch.object(continuation, "reserve", equip):
            return FLIGHT["measure"](
                stage, paths, origin, landmarks, loc, reg, words, clock
            )

    base = FLIGHT["NATIVE"]["acquire"](width, 0, timed=watch, timed_after_two=True)
    groups = iter(panels)
    cases = {}
    for guide, study in base["trials"].items():
        for occ, arm in study.items():
            ordinary = arm["trials"]["15/2"]["timing"]
            for (name, book), row in zip(
                ordinary["runs"].items(), next(groups), strict=True
            ):
                assert set(row) == {str(j) for j in range(17, 23)}
                cases[f"{guide}/{occ}/{name}"] = row
    assert next(groups, None) is None and len(cases) == 32
    return cases


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    p.add_argument("--wide", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    width = 18 if args.wide else 14
    raw = json.dumps(acquire(width), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "pilot-reports.json.gz"
    if args.record:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(width, "collar; both report doses at 192 Y marks reproduced.")
