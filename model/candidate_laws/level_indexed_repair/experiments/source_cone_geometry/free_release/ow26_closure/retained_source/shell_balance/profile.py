"""Select exterior probes on the full standard, then apply them to every subset."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
CHART = LAB["RIG"]["chart"]


def survey(width):
    rig = LAB["prepare"](width)
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    homes, outer = rig["homes"], rig["groups"][-1]
    roster = {}

    def shoot(start, caller, budget, select):
        k = loc(caller)
        bank = reserve(start, [k] * budget)
        trials = []
        for _ in range(budget):
            old = bank.credit + bank.debit
            advance_reserved(bank, [k])
            assert bank.settled
            words = {}
            for j in np.flatnonzero(bank.credit + bank.debit != old):
                h = 2 * mesh.names[j // 2] + int(j % 2)
                if str(h) not in roster:
                    roster[str(h)] = dict(
                        doors=CHART(h),
                        incoming=[
                            2 * mesh.names[x // 2] + int(x % 2)
                            for x in mesh.priority[j]
                            if x >= 0
                        ],
                    )
                tape = bank.words(j)[int(old[j]) :].tobytes()
                for word in tape:
                    if word % 8 < 3:
                        peer = CHART(h)[word % 8]
                        if peer // 2 not in mesh.names:
                            raise ValueError(
                                f"Clipped roster at {h}, {peer}, width {width}"
                            )
                words[str(h)] = tape.hex()
            trials.append(words)
            if select and any(str(h) in words for h in homes):
                break
        return trials

    full, _ = rig["source_bank"](rig["sources"]["paid"])
    training = {str(u): shoot(full, u, 128, True) for u in outer}
    probes = {}
    for h in homes:
        programs = [
            (len(t), int(origin))
            for origin, t in training.items()
            if set(t[-1]).intersection(map(str, homes)) == {str(h)}
        ]
        if programs:
            probes[str(h)] = min(programs)
    tests = {}
    for arm, grants in rig["sources"].items():
        start, _ = rig["source_bank"](grants)
        tests[arm] = {
            h: shoot(start, caller, number, False)
            for h, (number, caller) in probes.items()
        }
    return dict(
        homes=homes,
        outer=outer,
        training=training,
        probes=probes,
        tests=tests,
        rosters=roster,
    )


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    record = cli.parse_args().record
    result = survey(14)
    assert result == survey(18)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "profile.json.gz"
    if record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Qualifying admissions and exterior callers:", result["probes"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
