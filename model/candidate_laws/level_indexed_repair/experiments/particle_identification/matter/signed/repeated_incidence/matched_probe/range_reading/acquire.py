"""Recreate the crossed work openings, then purchase ordinary radar exposures."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
original = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere = original["sphere"]
ROUTE = original["GUIDES"][0][0]


def run(width, doses):
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    results = []
    for g, guide in enumerate(original["GUIDES"]):
        for pri in (0, 1):
            ready, ids, roster = original["open_bank"](
                guide, old["reporters"], width, pri
            )
            arm = dict(
                guide=g,
                priority=pri,
                roster={str(u): roster[str(u)] for u in ROUTE},
                trials=[],
            )
            # Pay the detector on matched copies of the very opening used for radar.
            reference = next(
                panel
                for panel in old["panels"]
                if panel["guide"] == g and panel["priority"] == pri
            )
            source, probe = ROUTE[-1], ROUTE[0]
            settings = ((source, source), (probe, guide[0][-1]))
            arm["work"] = []
            for turns in (settings, settings[::-1]):
                sample = sphere.reserve(ready, [ids[payer] for payer, _ in turns])
                legs = [
                    original["take_leg"](sample, ids, payer, branch)
                    for payer, branch in turns
                ]
                receipt = dict(
                    source=0,
                    probe=0,
                    sourceFirst=turns == settings,
                    legs=legs,
                    task=original["task"](sample, ids),
                    inventory=original["inventory"](sample, ids, old["reporters"]),
                )
                assert receipt in reference["runs"]
                # Store actual paid words; the earlier assay archive holds the verified inventory.
                arm["work"].append(
                    {key: receipt[key] for key in ("sourceFirst", "legs", "task")}
                )
            for route in (ROUTE, ROUTE[::-1]):
                for dose in doses:
                    u = ids[route[0]]
                    grant = {u: dose} if dose else {}
                    sample = sphere.reserve(ready, grant)
                    sphere.advance_reserved(sample, grant)
                    assert sample.settled and not sample.remaining
                    journals = {
                        str(s): sample.words(ids[s]).tobytes().hex() for s in ROUTE
                    }
                    arm["trials"].append(
                        dict(caller=route[0], dose=dose, books=journals)
                    )
            results.append(arm)
    return dict(route=ROUTE, panels=results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    a = cli.parse_args()
    assert __debug__
    doc = {str(width): run(width, [0, 384, 768]) for width in (5, 9)}
    raw = json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if a.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced ordinary radar pulses, both caller roles, priorities and collars."
    )
