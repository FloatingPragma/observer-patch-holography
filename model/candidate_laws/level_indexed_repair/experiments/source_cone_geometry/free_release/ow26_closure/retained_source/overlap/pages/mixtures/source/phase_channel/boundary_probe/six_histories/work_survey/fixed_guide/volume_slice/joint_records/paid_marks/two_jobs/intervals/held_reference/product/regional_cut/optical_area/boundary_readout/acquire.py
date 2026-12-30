"""A new exterior caller buys a signal just after Z hears the source report."""

from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
G = OLD["G"]
load = OLD["load"]


def capture(dose, paired):
    original = load(OLD["P"]["PARENT"]["PREP"]["JOBS"] / "jobs.json.gz")["5"]
    survey = load(HERE.parent / "held.json.gz")
    geometry = load(G["HERE"] / "books.json.gz")["5"]
    z, ack = original["z"], original["ack"]
    vertices, chart = survey["vertices"], survey["roster"]
    outer = sorted(
        {
            u
            for h in vertices
            for u in chart[str(h)]["doors"]
            if u is not None and str(u) in chart
        }
        - set(vertices)
    )
    # Park a matched dose at the physically most distant working site in this panel.
    frontier = set(vertices)
    reached = set(frontier)
    while frontier:
        last = frontier
        frontier = {
            u
            for h in frontier
            for u in chart[str(h)]["doors"]
            if u is not None and str(u) in chart and u not in reached
        }
        reached.update(frontier)
    park = min(last)
    assert park not in set(vertices) | set(outer)
    cases = iter(
        (key, mode) for key, modes in original["cases"].items() for mode in modes
    )
    forward = G["RELAY"]["forward"]
    result = dict(vertices=vertices, exterior=outer, park=park, dose=dose, samples={})

    def inspect(bank, rig, record, *args):
        key, mode = next(cases)
        if mode not in ("EE", "LL"):
            return forward(bank, rig, record, *args)
        name = f"{key} {mode}"
        ask = G["RELAY"]["REPORT"]["ask"]
        pay = ask.__globals__["pay"]

        def watch(branch, payer):
            ticket = pay(branch, payer)
            if ticket and ticket[:2] == [str(ack), str(z)]:
                assert name not in result["samples"] and not branch.remaining
                shots = {}
                for h in [None, park, "both"] if paired else [None, park, *outer]:
                    if h == "both":
                        sources = [
                            u for u in outer if str(u).endswith(("364098", "364100"))
                        ]
                        assert len(sources) == 2
                        funding = sorted(sources) * dose
                    else:
                        funding = [] if h is None else [h] * (2 if paired else 1) * dose
                    end = rig["give"](branch, funding)
                    assert end.settled and not end.remaining
                    shots[str(h)] = record(branch, end)
                assert shots["None"] == survey["samples"][name]["zero"]
                result["samples"][name] = dict(ticket=ticket, shots=shots)
            return ticket

        with patch.dict(ask.__globals__, {"pay": watch}):
            return forward(bank, rig, record, *args)

    with patch.dict(G["RELAY"], {"forward": inspect}):
        assert G["capture"]("5") == geometry
    return result


if __name__ == "__main__":
    flags = set(sys.argv[1:])
    if not __debug__ or flags - {"--held", "--record", "--paired"}:
        raise SystemExit("Use assertions, optionally --held, --record.")
    dose = 2 if "--held" in flags else 1
    raw = json.dumps(
        capture(dose, "--paired" in flags), sort_keys=True, separators=(",", ":")
    ).encode()
    stem = "held" if dose == 2 else "books"
    path = HERE / (("pair-" if "--paired" in flags else "") + stem + ".json.gz")
    if "--record" in flags:
        with path.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Reproduced exterior illuminations at", dose, "grant(s) per source.")
