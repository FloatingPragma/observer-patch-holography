"""Check the forecast commitments, held controls, second receiver and a corrupted copy."""
from hashlib import sha256
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from model.candidate_laws.unison import continuum, issued, observer, reader

RECORDS = Path(__file__).with_name("unison_records")
RUNS = ("4804", "441547330")


def replay(run):
    saved = json.loads((RECORDS / run / "result.json").read_bytes())
    for name, digest in saved["files"].items():
        if sha256((RECORDS / run / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed {name}")
    with patch.object(reader, "ROOT", RECORDS):
        forecast = issued.score(run)
        second = observer.receive(run, who=15)[3]
        comparison = continuum.fit(run)
        log, data = reader.read(run)
    if (forecast["receipt"] != saved["receipt"] or
            second["active_sha256"] != forecast["receipt"]["active_sha256"]):
        raise ValueError("No common record")
    if any(forecast[k] != saved[k] for k in ("issued", "answered", "unanswered")):
        raise ValueError("Changed forecast counts")
    if forecast["answered"] != comparison["live"]["windows"]:
        raise ValueError("Mismatched target selection")
    for key, control in (("field_mse", "continuum"), ("raw_mse", "raw_local_mse"),
                         ("zero_field_mse", "zero"), ("zero_raw_mse", "raw_local_zero")):
        np.testing.assert_allclose(forecast[key], saved[key], rtol=1e-7)
        np.testing.assert_allclose(forecast[key], comparison["live"][control], rtol=1e-7)
    with np.load(RECORDS / run / "versions.npz") as a:
        packets = list(observer.packets(log, data, dict(a)))
    packets[0]["close"] = packets[0]["close"].copy()
    packets[0]["close"][0, 0] += 1.
    try:
        observer.unpack(packets)
    except ValueError as error:
        if str(error) != "conflicting copies":
            raise
    else:
        raise ValueError("Conflicting copy accepted")
    return dict(observer_15=second, observer_0=forecast["receipt"],
                strict_repairs=log["strict_repairs"], corrupt_copy="rejected",
                live=comparison["live"], worst_error_bins=comparison["worst_error_bins"])


if __name__ == "__main__":
    print(json.dumps({r: replay(r) for r in RUNS}, indent=2, allow_nan=False))
