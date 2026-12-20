"""Radius change forced by bounded optical timing under unit proper steps."""

import json
import numpy as np

from . import clock, slack


def directions(x, w):
    t, j, p, f = x.T
    q = slack.SCALE
    h = (j != 0) * w
    extension = h[:, None] + h[None, :]
    past = (p[None, :] - p[:, None] + (j[None, :] != 0)) * q + extension
    future = (f[None, :] - f[:, None] + (j[:, None] != 0)) * q + extension
    dt = (t[None, :] - t[:, None]) * q
    return (dt > past) & (dt > 0), (dt > future) & (dt > 0)


def read(key):
    rows = slack.tracks(key)
    signed = clock.read(key)[2]
    results = []
    for width in [slack.WIDTH[key], int(max(map(slack.parked, rows)) * slack.SCALE)]:
        cases = []
        peaks = []
        for x in rows:
            up, down = directions(x, width)
            cases.append([up.any(), down.any(), up.any() and down.any()])
            t, j = x.T[:2]
            y = signed[t - 1, j]
            for b in np.flatnonzero(up.any(0) & down.any(1) & (y != 0)):
                for a in np.flatnonzero(up[:, b] & (y != 0)):
                    for c in np.flatnonzero(down[b, :] & (y != 0)):
                        peaks.append(np.c_[x, y][[a, b, c]].tolist())
        n, m, both = map(int, np.sum(cases, 0))
        results.append(
            dict(width=width, outward=n, inward=m, both=both, signed_peaks=peaks)
        )
    return results


if __name__ == "__main__":
    print(json.dumps({k: read(k) for k in slack.WIDTH}, indent=2))
