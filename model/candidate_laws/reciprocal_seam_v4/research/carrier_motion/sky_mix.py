"""Use only the twelve native colour preparations to set all angular windows.

The polarizations of the finer detector are dispensed with. The current
sampling, channel weights and common time calibration are still supplied.
"""

import gzip
import hashlib
import json
import sys
from math import pi

import numpy as np

from ..conformal_path import sky
from . import flight, inside_sky, meeting_source, meetings, one_colour, sky_pulses
from .registration import HERE

FILE = HERE / "sky_mix.json.gz"
PILOT = ([0, 1, 4], [5, 8, 9])


def mixture(pilot, gram, order):
    # Recover all twelve lines from pass differences at three local probes.
    # The only continuous settings are probabilities of a classical lottery.
    a = np.linalg.cholesky(gram[np.ix_(pilot, pilot)])
    axes = np.linalg.solve(a, gram[pilot]).T
    assert abs(axes @ axes.T - gram).max() < 1e-12
    weights, n = sky.channels(order)
    lottery = (1 + n[:, 1:] @ axes.T) / 12
    assert lottery.min() > -1e-15
    lottery = np.maximum(lottery, 0)
    assert abs(lottery.sum(axis=1) - 1).max() < 1e-12
    return weights / (4 * pi), lottery


def generate():
    raw = inside_sky.read()
    archive, frames = meetings.read()
    table = one_colour.counts(frames["fork"], "terminal")
    profile, _ = sky_pulses.settings(table)
    settings = flight.spectrum()
    gram = np.einsum("aij,bji->ab", settings, settings - settings.conj()).real
    rows = []
    for bank, pilot in enumerate(PILOT):
        ballots = sky_pulses.steps(archive, bank)
        native = sky_pulses.gains(profile, ballots, settings)
        weights, lottery = mixture(pilot, gram, 16)
        f = native @ lottery.T
        signals = sky_pulses.ordered(weights, f, raw["pairs"])
        control = sky_pulses.ordered(
            np.full(12, 1 / 12), 1 + (native - 1) / 3, raw["pairs"]
        )
        rows.append(
            {
                "team": sky_pulses.TEAMS[bank],
                "bearings": len(weights),
                "trace": signals.round(11).tolist(),
                "twelve": control.round(11).tolist(),
            }
        )
    return {"parent_unpacked_sha256": inside_sky.PIN, "receivers": rows}


def run():
    base = inside_sky.read()
    data = gzip.decompress(FILE.read_bytes())
    sample = json.loads(data)
    assert sample["parent_unpacked_sha256"] == inside_sky.PIN
    rows = []
    positions = []
    for i, tape in enumerate(sample["receivers"]):
        team = tape["team"]
        result, v, _, _ = inside_sky.check(base, tape, team)
        control = inside_sky.check(
            base, {"bearings": 12, "trace": tape["twelve"]}, team
        )[0]
        ref = base["receivers"][i]
        assert ref["team"] == team
        q, _, d = inside_sky.tables(base, ref["tapes"][-1]["trace"])
        full = inside_sky.infer(q, d)[0]
        rows.append(
            {
                "team": team,
                **result,
                "matched_twelve": control,
                "rescaled_coordinate_error": float(np.max(abs(full - 3 * v))),
            }
        )
        positions.append(v)
    return {
        "manifest_sha256": meeting_source.read()["manifest_sha256"],
        "unpacked_sha256": hashlib.sha256(data).hexdigest(),
        "banks": rows,
        "team_gap": float(np.max(abs(positions[1] - positions[0]))),
    }


if __name__ == "__main__":
    if "--produce" in sys.argv or "--verify" in sys.argv:
        data = json.dumps(generate(), separators=(",", ":")).encode()
        if "--verify" in sys.argv:
            assert gzip.decompress(FILE.read_bytes()) == data
        else:
            FILE.write_bytes(gzip.compress(data, mtime=0))
    print(json.dumps(run(), indent=2))
