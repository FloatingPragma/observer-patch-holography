"""Check the frozen charged returns against an independent modal calculation."""

import json

import numpy as np

from ..... import survey
from .....bulk import repeat
from .. import crossing
from . import bath, read


def trial(rng, field, price, counts, writes):
    ledger = [bath.analyser(field, price, counts, writes, phase) for phase in (1, -1j)]
    hits = rng.binomial(read.TRIALS, [arm["probability"] for arm in ledger])
    return hits, ledger


def compare(home, pattern, calibration, records, modes, retain):
    rng = np.random.default_rng([2026120202, home, 36, int(retain)])
    gain_hits = rng.binomial(read.TRIALS, calibration["AB_hits"])
    s = read.calibrate(gain_hits)
    energy = np.linalg.norm(crossing.emulator(pattern))
    fields = {key: modes.spectrum(signs) for key, signs in read.LOAD.items()}

    def shift(key, t):
        return read.correction(s, records[key][t-1], key)

    first = {}
    for key in ("add", "hole"):
        hits, ledger = trial(rng, fields[key], energy, 4, 1)
        first[key] = dict(hits=hits, work=ledger, **read.infer(hits, shift(key, 1)))

    tests = []
    for key, counts, t in read.SETTINGS:
        pred, pad = read.forecast(first, key, counts, shift(key, t))
        price = energy*(2 if key == "pair" else 1)
        hits, ledger = trial(rng, fields[key], price, counts, t)
        theta, uncertainty, contrast = read.read(hits)
        radius = pad+uncertainty
        result = dict(load=key, counts=counts, writes=t, predicted=pred, hits=hits,
                      observed=theta, error=abs(read.wrap(theta-pred)), allowance=radius,
                      visibility=contrast, work=ledger)
        if key == "pair":
            a, b = [shift(name, t) for name in ("add", "hole")]
            alternative, tol = read.forecast(first, key, counts, np.add(a, b))
            result.update(independent_error=abs(read.wrap(theta-alternative)),
                          independent_allowance=tol+uncertainty)
        tests.append(result)
    return dict(gain_hits=gain_hits, phase=s, first=first, tests=tests)


def run():
    data = survey.recover()
    chart, gates, calibration, digest = read.apparatus()
    if calibration["manifest"] != survey.screen_inputs.MANIFEST:
        raise ValueError("Check registration")
    records = {key: [read.response(chart, gates, key, t) for t in (1, 2, 3)]
               for key in read.LOAD}
    patterns = [repeat.recover(data, optical)[0] for optical in (True, False)]
    out = {}
    for label, retain in (("fixed", True), ("omit", False)):
        modes = bath.resolve(chart, gates, retain)
        spectra = {k: modes.spectrum(v).report() for k, v in read.LOAD.items()}
        homes = {home: compare(home, pattern, calibration, records, modes, retain)
                 for home, pattern in zip(data.homes, patterns, strict=True)}
        out[label] = dict(spectra=spectra, homes=homes)
    return dict(manifest=calibration["manifest"], extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, flux_sha256=digest, gates=gates,
                faces=len(chart.area), trials=read.TRIALS, records=records, models=out)


def encode(x):
    return x.tolist() if isinstance(x, np.ndarray) else str(x)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=encode))
