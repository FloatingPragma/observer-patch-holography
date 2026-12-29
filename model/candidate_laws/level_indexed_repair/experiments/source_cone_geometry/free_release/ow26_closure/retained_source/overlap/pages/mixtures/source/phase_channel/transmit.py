"""Let four local readers pay for the report indicated by their own retained pages."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE / "acquire.py"))


def capture(width, full_dates=False):
    rows = {}
    extra_roster = {}

    def report(rig, bank, source, message, record):
        loc, homes = rig["loc"], rig["homes"]
        panel = rig["panel"]
        (z,) = (h for h in homes if str(h).endswith("364096"))
        sites = list(zip(panel["writers"], panel["callers"], strict=True))
        if full_dates:
            right = panel["path"][-7]
            assert str(right).endswith("152156")
            sites = [(a, b, c) for (a, b), c in zip(sites, (23, right), strict=True)]
        tests = {}
        programs = {"ordinary": None}
        if full_dates and source == message == "00":
            programs.update(
                {f"pilot{a}{b}": (a, b) for a in range(3) for b in range(3)}
            )
        if not full_dates:
            programs["reversed"] = None
        for program, pilot in programs.items():
            funded = []
            meters = []
            for i, pair in enumerate(sites):
                for role, h in enumerate(pair):
                    stamp, author = divmod(int(bank.page[loc(h), (0, 7)[i]]), 1 << 32)
                    assert author and homes[author - 1] == pair[0]
                    meters.append([h, homes[author - 1], stamp])
                    selected = (
                        stamp - 2
                        if full_dates
                        else (stamp % 2) ^ (program == "reversed" and i == 0)
                    )
                    if pilot is not None:
                        selected = pilot[i]
                    if selected == role:
                        funded.append(h)
            assert len(funded) == 2
            end = rig["give"](bank, [h for h in funded for _ in range(16)])
            frames = record(bank, end)
            for h in frames:
                ix = loc(int(h))

                def label(site):
                    return homes[site] if 0 <= site < len(homes) else None

                extra_roster[h] = {
                    "doors": [label(site) for site in bank.a.near[ix]],
                    "incoming": [label(site) for site in bank.a.priority[ix]],
                }
            tests[program] = {
                "funded": funded,
                "meters": meters,
                "words": frames,
                "clock": [int(bank.credit[loc(z)]), int(end.credit[loc(z)])],
            }
        rows[source + "/" + message] = tests

    prep = PREP["capture"](width, on_report=report)
    frozen = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))[
        str(width)
    ]
    # The callbacks extend the roster with receivers of the later pulse.
    assert prep["shots"] == frozen["shots"] and prep["w"] == frozen["w"]
    return {"tests": rows, "roster": extra_roster}


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in (
        [],
        ["--record"],
        ["--dates"],
        ["--dates", "--record"],
    ):
        raise SystemExit(
            "Use assertions. --dates reports whole dates. --record creates a missing archive."
        )
    full_dates = "--dates" in args
    data = {str(width): capture(width, full_dates) for width in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / ("dates.json.gz" if full_dates else "reports.json.gz")
    if "--record" in args:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Reproduced both locally triggered reports on all 32 source/message preparations."
    )
