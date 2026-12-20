"""Score both named second-write measurements on the complete pairs."""

from fractions import Fraction
import json
import numpy as np
from ..unison_reply import packet, front
from . import cone_runs as C, signal_mean as M, signal_runs as S


def report():
    a = C.HERE / "signal_mean.json"
    pred = json.loads(a.read_text())
    if pred != M.forecast():
        raise ValueError("changed prediction")
    original, t, h = C.originals()[M.SEED]
    rays = C.aligned(original, t, M.SITE)
    values = np.zeros((S.N, 2, 2), int)
    writes = 0
    offers = {}
    for (k, pol), probe, (info, u, g) in S.load():
        j = int(pol < 0)
        if probe is not None or len(g) < 2 or g[0, M.SITE] != pol:
            raise ValueError("opening")
        writes += len(g)
        np.testing.assert_array_equal(np.delete(g[0], M.SITE), np.delete(h[0], M.SITE))
        expect = t["view"][0].copy()
        expect[M.SITE] = rays[j]
        np.testing.assert_allclose(u["view"][0], expect, atol=1e-11, rtol=0)
        for channel in ("lo", "hi", "close", "lab", "rate"):
            np.testing.assert_array_equal(u[channel][0], t[channel][0])
        np.testing.assert_array_equal(u["lab"][1], pred["arms"][j]["visits"])
        draw = np.stack([u["lo"][1], u["hi"][1]]).tobytes()
        if j == 0:
            offers[k] = draw
        elif offers[k] != draw:
            raise ValueError("unmatched offers")
        words = front._words(info)
        np.testing.assert_array_equal(words[0], front._words(original)[0])
        for n, (site, slot) in enumerate(M.SENSORS):
            values[k, j, n] = words[1, site, slot] // 3 % 3
    if len(set(offers.values())) != S.N:
        raise ValueError("duplicate draws")
    results = []
    for idx, (site, slot) in enumerate(M.SENSORS):
        data = values[:, :, idx]
        diff = data[:, 0] - data[:, 1]
        se = float(diff.std(ddof=1) / np.sqrt(S.N))
        predicted = float(Fraction(pred["changes"][idx]))
        results.append(
            dict(
                site=site,
                slot=slot + 1,
                predicted=predicted,
                means=data.mean(axis=0).tolist(),
                difference=float(diff.mean()),
                se=se,
                agrees=bool(abs(diff.mean() - predicted) <= 3 * se),
                histogram=np.bincount(diff + 2, minlength=5).tolist(),
            )
        )
    return dict(
        receipt=packet.digest(S.paths("signal")[0]),
        forecast=packet.digest(a),
        pairs=S.N,
        writes=writes,
        results=results,
    )


if __name__ == "__main__":
    path = C.HERE / "signal_read.json"
    data = report()
    if path.exists() and json.loads(path.read_text()) != data:
        raise ValueError("changed reading")
    path.write_text(json.dumps(data, indent=2) + "\n")
    print(data)
