"""Repeat the actual acknowledgement and keep the complete paid forward/return notebooks."""

from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
G = P["GEOM"]
load = P["load"]


def capture(dose):
    original = load(P["PARENT"]["PREP"]["JOBS"] / "jobs.json.gz")["5"]
    signed = load(HERE.parent / "books.json.gz")
    geometry = load(G["HERE"] / "books.json.gz")["5"]
    z, ack = original["z"], original["ack"]
    vertices = geometry["landmarks"]
    samples = iter(
        (a, b) for a, controls in original["cases"].items() for b in controls
    )
    forward = G["RELAY"]["forward"]
    panel = {"vertices": vertices, "dose": dose, "samples": {}}

    def inspect(bank, rig, record, *args):
        key, mode = next(samples)
        name = f"{key} {mode}"
        if mode not in ("EE", "LL"):
            return forward(bank, rig, record, *args)
        ask = G["RELAY"]["REPORT"]["ask"]
        pay = ask.__globals__["pay"]
        mesh, homes, loc = rig["mesh"], rig["homes"], rig["loc"]

        def names(route):
            return [homes[i] if 0 <= i < mesh.sink else None for i in route]

        if "roster" not in panel:
            panel["roster"] = {
                str(h): {
                    "doors": names(mesh.near[loc(h)]),
                    "incoming": names(mesh.priority[loc(h)]),
                }
                for h in homes
                if mesh.active[loc(h)]
            }

        def watch(branch, payer):
            ticket = pay(branch, payer)
            if ticket and ticket[:2] == [str(ack), str(z)]:
                assert name not in panel["samples"]
                assert (
                    ticket == signed[name]["ticket"]
                    and record(bank, branch) == signed[name]["prefix"]
                )
                previous = signed[name]["survey"]

                def buy(h, n, old=None):
                    end = rig["give"](branch, [h] * n)
                    assert end.settled and not end.remaining
                    words = record(branch, end)
                    if old is not None:
                        assert {k: words.get(k, "") for k in old} == old
                    return words

                columns = {
                    str(h): buy(
                        h,
                        dose,
                        previous["columns"]["96"][str(h)] if dose == 96 else None,
                    )
                    for h in vertices
                }
                panel["samples"][name] = {
                    "clock": {str(h): int(branch.credit[loc(h)]) for h in vertices},
                    "zero": buy(z, 0, previous["empty"]),
                    "columns": columns,
                }
            return ticket

        with patch.dict(ask.__globals__, {"pay": watch}):
            return forward(bank, rig, record, *args)

    with patch.dict(G["RELAY"], {"forward": inspect}):
        assert G["capture"]("5") == geometry
    assert set(panel["samples"]) == set(signed)
    return panel


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--held", "--record"}:
        raise SystemExit("Enable assertions. --held selects the reserved dose.")
    dose = 48 if "--held" in sys.argv[1:] else 96
    raw = json.dumps(capture(dose), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("held.json.gz" if dose == 48 else "books.json.gz")
    if "--record" in sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All eight preparations and 40 independent full station-book acquisitions verified at dose",
        dose,
    )
