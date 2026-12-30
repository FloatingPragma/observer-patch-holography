"""Survey copies of the committed service that delivered the last required tag."""

from pathlib import Path
from runpy import run_path
import json
import gzip
import sys

HERE = Path(__file__).resolve().parent
SKY = run_path(str(HERE.parent / "sky.py"))
LAB = SKY["LAB"]


def purchase(run, loc, record, vertices, chart, dose):
    from continuation import reserve, advance_reserved

    m = vertices[2]
    sites = sorted(set(vertices) | set(chart[str(m)]["incoming"]))
    members = sorted(
        {
            j
            for h in sites
            for j in [h, *chart[str(h)]["doors"], *chart[str(h)]["incoming"]]
            if j is not None
        }
    )
    meters = {
        str(h): [int(run.hand[loc(h)]), int(run.credit[loc(h)]), int(run.debit[loc(h)])]
        for h in members
    }

    def buy(h):
        grants = [] if h is None else [loc(h)] * dose
        copy = reserve(run, grants)
        advance_reserved(copy, grants)
        assert copy.settled and not copy.remaining
        pages = record(run, copy)
        return {str(h): pages.get(str(h), "") for h in members}

    return dict(local=meters, zero=buy(None), columns={str(h): buy(h) for h in sites})


def capture(dose):
    base = LAB["load"](HERE.parents[2] / "held.json.gz")
    sky = LAB["load"](HERE.parent / "sky.json.gz")
    output = {}
    for name, opening in LAB["openings"]().items():
        bank, loc, record = opening
        rows = {}
        for gate in (2, 40, 43):
            snapshots = []

            def snap(run):
                survey = purchase(
                    run, loc, record, base["vertices"], base["roster"], dose
                )
                survey["prefix"] = record(bank, run)
                snapshots.append(survey)

            full = SKY["exposure"](opening, base["vertices"], gate, 15, at_return=snap)
            assert full == sky["samples"][name][f"{gate}/15"] and len(snapshots) == 1
            rows[str(gate)] = snapshots[0]
        output[name] = rows
    return dict(dose=dose, samples=output)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--held"}:
        raise SystemExit("Enable assertions.")
    dose = 48 if "--held" in sys.argv else 96
    target = HERE / f"range-{dose}.json.gz"
    raw = json.dumps(capture(dose), sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Survey reproduced at", dose, "grants per buyer.")
