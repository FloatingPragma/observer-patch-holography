"""Transfer the pulse ruler to O's actual K21 reception on the Level 202 fork."""

import argparse
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
ECHO_PATH = (
    HERE
    / "../../../../../../source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/flight_pair/fork_echo"
).resolve()
ECHO = run_path(str(ECHO_PATH / "acquire.py"))


def one_echo(bank, chart, homes):
    grants = {h: 24 for h, v in A["depth"](chart, homes[0]).items() if v <= 3}
    readings = [
        A["pulse"](bank, chart, u, v, grants, "on") for u, v in permutations(homes, 2)
    ]
    readings.append(A["pulse"](bank, chart, homes[1], homes[2], grants, "wait"))
    return readings


def acquire(width, survey_at=one_echo):
    stages = {}
    roster = {}

    def after(bank, paths, landmarks, loc, reg, words, clock, stage):
        i = stages.get(stage, 0)
        stages[stage] = i + 1
        if i != 4:
            return {"omit": True}
        _, p, y, f, o = landmarks
        homes = [loc(h) for h in (y, f, o, p)]
        chart = {
            h: [list(map(int, bank.near[h])), list(map(int, bank.priority[h]))]
            for h in range(bank.a.sink)
            if bank.a.active[h]
        }
        if roster:
            assert roster == chart
        else:
            roster.update(chart)
        saved = {str(h): [int(x) for x in clock(bank, h)] for h in (y, f, o, p)}
        readings = survey_at(bank, chart, homes)
        return dict(homes=homes, ids=[y, f, o, p], clocks=saved, pulses=readings)

    rows = ECHO["capture"](width, "both", 21, on_return=after)
    out = {}
    for guide, panel in rows.items():
        for occ, case in panel.items():
            for key, book in case["runs"].items():
                survey = book["survey"]
                if key == "222/long":
                    assert "pulses" in survey
                    out[f"{guide}/{occ}"] = survey
                else:
                    assert survey == {"omit": True}
    assert len(out) == 4 and set(stages.values()) == {8}
    return dict(chart=roster, cases=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int, choices=(14, 18))
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    A["CLOCK"]["LAB"]["archive"](
        HERE / f"fork-{opts.width}.json.gz", acquire(opts.width), opts.record
    )
    print(
        "Checked two-way survey at four registered Level 202 receptions, collar",
        opts.width,
    )
