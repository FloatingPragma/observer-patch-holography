"""Freeze every terminal forecast from independent reverse-order purchases."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "readout.py"))


def forecast():
    predicted = {}
    for key, panel in R["archive"]("calibration").items():
        sources = panel["src"]
        sites = R["roster"](panel)
        cases = {}
        for u in panel["buyers"]:
            for dose in (1, 8, 32, 128, 512):
                name = f"{u}/{dose}"
                blank, *after = panel[name]
                assert blank[:3] == [u, dose, 0]
                empty, cuts, hits = R["receipt"](
                    sites, panel["sink"], blank, set(sources), {}
                )
                rows = []
                for s, shot in zip(sources, after, strict=True):
                    assert shot[:2] == [s, 1]
                    _, _, finish = R["receipt"](sites, panel["sink"], shot, empty, cuts)
                    assert len(finish) == 1 and finish.total() == 1
                    delta = hits + finish
                    delta[f"home/{s}"] -= 1
                    assert min(delta.values()) >= 0 and delta.total() == dose
                    rows.append({"extra": next(iter(finish)), "expected": +delta})
                cases[name] = rows
        predicted[key] = cases
    return predicted


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates the forecast.")
    raw = json.dumps(forecast(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "forecast.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(raw)
    assert raw == path.read_text()
    print("120 complete terminal histograms frozen from reverse-order receipts.")
