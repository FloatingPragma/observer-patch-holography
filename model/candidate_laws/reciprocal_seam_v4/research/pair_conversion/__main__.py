"""Reproduce the finite detector readings without a catalogue or an absolute unit."""

import json

import numpy as np

from . import contact, meter, path, work


def replay():
    bank = {t: [contact.reports(0, t, n) for n in (0, 1)] for t in meter.STOPS}
    gap, freq, weights = meter.read(bank)
    words, h = path.release((0, -1), range(3), live=True)
    arrivals = [word[2] == (5, 0) for word in words]
    _, held = path.release((0,), range(2))
    predictions = []
    for t in (2, 8, 19, 51, 102):
        prediction = meter.predict(contact.reports(0, t, 0), t, freq, weights, 2)
        direct = meter.fringe(path.detect(path.pulse(held, t)))
        v = path.pulse(h, t)
        predictions.append(dict(count=t, predicted=[prediction.real, prediction.imag],
                                detected=[direct.real, direct.imag],
                                arrival=float(np.linalg.norm(v[arrivals])**2)))
    return dict(binary_reports={t: [table.tolist() for table in tables]
                                for t, tables in bank.items()},
                gap_per_count=gap, frequencies=freq.tolist(), weights=weights.tolist(),
                work=work.work(freq), checks=predictions, electron_mass=None)


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
