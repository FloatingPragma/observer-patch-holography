"""Rebuild the compact player export from the verified two-release journals."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, *values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=name, value=str(value)) for name, value in values],
        evidence="README.md",
    )


def deck():
    read = run_path(str(HERE / "read.py"))
    measured = read["measure"](202)
    assert measured == read["measure"](1)
    counts, _, conditional, parity = measured
    free = read["free_flights"](202)
    assert free == read["free_flights"](1)
    assert all(
        read["bounds"](mask)[:2] == pair
        for mask, pair in zip((0, 63), free, strict=True)
    )
    both = counts[True, True]
    hit = both + counts[True, False]
    early = sum(conditional[False][t] for t in (1, 3))
    return dict(
        id="continuing-catcher-pulses",
        rows=["OW-30", "OW-31"],
        title="Does a catcher remember its first arrival?",
        preparation="Admit two single grants at 32670721 on the same six-station ring. A separate motor keeps paying catcher 32670726 through both releases.",
        scope="The earlier paid route predicts the next capture. The alternating arrival bins depend on the guide and the motor setting. A bound transition frequency remains open.",
        frames=[
            frame(
                "Compare two releases on one guide",
                "The first deposit stays in its catcher. The source then admits a second grant with the working doors as the first release left them.",
                "Catcher 32670726 records the payer on every receipt across 320 openings.",
                "The second grant is admitted at the catcher's fifteenth motor mark.",
                "Each pulse reaches this catcher equally often. The first hit makes a second hit less likely on these same openings.",
                ("First catches", hit),
                ("Second catches", both + counts[False, True]),
                ("Both caught", both),
            ),
            frame(
                "Withhold the second flight",
                "Advance each surveyed door by the issues on the first flight. Use the matching solo preparation to predict the later path.",
                "The same catcher classifies every second hit as early or late using its own receipts.",
                "Two fresh copies postpone the second grant to motor marks 16 and 17. Every predicted path survives both waits.",
                "Every early second hit follows a first miss. Every late one follows a first catch.",
                ("Early after first miss", early),
                ("Late after first hit", both),
                ("Matched openings", sum(counts.values())),
            ),
            frame(
                "Change the clock at the same catcher",
                "On the six-station ring every return to the source takes an even number of ring steps before the final outward payment.",
                "The isolated releases reach the source's own catcher in seven populated bins, all odd on the faster schedule.",
                "Giving the motor one job per science issue instead of a full three-job turn dates precisely the same routes differently.",
                "The alternating pattern changes on the catcher clock. Each flight makes one terminal payment.",
                ("Fast odd-even contrast", parity["clock-first"]),
                ("Slower contrast", parity["divided"]),
            ),
            frame(
                "Follow the longest free flight",
                "Use the same six initial ring doors. Allow their exterior neighbours to forward by giving each one resident before launch.",
                "The source receives two returns with the near collectors and five with the farther collectors. Both ends sign every transfer.",
                "The source counts incoming receipts. Flight lengths here count contacts along the path.",
                "Both unrestricted releases attain the exact ceilings for their respective outlet arrangements.",
                ("Near contacts", free[0][0]),
                ("Far contacts", free[1][0]),
                ("Far source returns", free[1][1]),
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing export.")
    data = json.dumps(deck(), indent=2, ensure_ascii=False) + "\n"
    dest = HERE / "replay.json"
    if sys.argv[1:] and not dest.exists():
        with dest.open("x") as f:
            f.write(data)
    assert dest.read_text() == data
    print("Verified four frames against both levels.")
