"""Acquire individual free releases after the previously recorded weak preparation."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
F = PREVIOUS["F"]
A, shot, weak = PREVIOUS["A"], PREVIOUS["shot"], PREVIOUS["weak"]


def capture():
    data, _, _, _ = F["calibration"]()
    old = F["BASE"]["load_file"](HERE.parent / "books.json.gz")
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    results = {}
    for q in (95, 97):
        for reverse in (False, True):
            opened, source = shot(blank, 5, q, reverse=reverse)
            panel = data["panels"][str(q)]
            assert source == panel["source"]
            science = weak(opened, panel["trials"]["18/1/1"], reverse)
            start, tape = shot(science, 0, 1, reverse=reverse)
            assert tape == old["books"][str(q)]["flights"]["0"]
            orders = {}
            for order in ((12,14), (14,12)):
                bank = start
                books = {}
                for donor in order:
                    bank, tape = shot(bank, donor, 1, reverse=reverse)
                    assert bank.settled
                    books[str(donor)] = tape
                orders["-".join(map(str,order))] = books
            if reverse:
                assert results[str(q)] == orders
            else:
                results[str(q)] = orders
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create the archive.")
    assert (HERE / "forecast.json").exists()
    raw = json.dumps(capture(), sort_keys=True, separators=(",",":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Verified eight single-unit flights individually under both service orders.")
