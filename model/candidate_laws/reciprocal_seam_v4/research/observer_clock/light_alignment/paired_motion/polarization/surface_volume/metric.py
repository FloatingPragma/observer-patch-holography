"""Infer a ruler from signed arrivals and neutral contacts, then ask for light returns."""

import json

import numpy as np

from ... import survey


def joined(data):
    """Use report 0 and the positive arrivals. Neither optical order nor a 3D basis."""
    signs = np.asarray(data["signs"])
    if not (np.all(abs(signs[:, :, 2]) == 1) and np.all(signs[:, :, 2] == -signs[:, :, 3])):
        raise ValueError("Unresolved terminal polarity")
    arrived = np.where(signs[:, :, 2] == 1, signs[:, :, 0], signs[:, :, 1])
    names = np.vstack([data["pairs"][0], arrived])
    table = np.asarray(data["routes"])
    legs = table[np.searchsorted(table[:, 0], names)]
    np.testing.assert_array_equal(legs[:, :, 0], names)
    u, v, w = legs[:, :, 1:].transpose(2, 0, 1)
    if not (np.all(u+v+w == 1) and np.all(w[:, 0] == w[:, 1])
            and np.all(v[:, 0] != v[:, 1])):
        raise ValueError("Incompatible surface records")
    order = np.argsort(v, axis=1)
    pairs = np.take_along_axis(names, order, axis=1)
    marks = np.column_stack((w[:, 0], np.sort(v, axis=1)))
    if len(np.unique(marks, axis=0)) != len(marks):
        raise ValueError("Two bookings have identical paired addresses")
    return pairs, marks


def moments(pairs, marks):
    patch, links, _ = survey.screen_patch.read()
    slots = np.searchsorted(patch, pairs)
    np.testing.assert_array_equal(patch[slots], pairs)
    p = survey.calibration(patch, links, slots[0])
    i, j, count = survey.routes(links, slots)
    d = marks[j]-marks[i]
    degree = np.bincount(np.r_[i, j], minlength=len(pairs))
    directions = np.unique(np.vstack([d, -d]), axis=0)
    full = degree == len(directions)
    if not full.any() or len(directions) != 16:
        raise ValueError("Check the two-surface routes")
    products = d[:, :, None]*d[:, None, :]
    arrays = np.zeros((2, len(marks), 3, 3), dtype=int)
    for endpoint in (i, j):
        np.add.at(arrays, (count-1, endpoint), products)
    complete = np.unique(arrays[:, full], axis=1)
    if complete.shape[1] != 1:
        raise ValueError("Complete stars disagree")
    average = arrays.mean(axis=1)
    return dict(p=p, full=int(full.sum()), single=complete[0, 0], double=complete[1, 0],
                all_starts=p*(1-p)*average[0]+p*p*average[1])


def ruler(d, unit):
    gram = np.linalg.inv(d)
    if np.linalg.eigvalsh(gram).min() <= 0:
        raise ValueError("No positive ruler")
    return gram/(unit @ gram @ unit)


def distances(gram, delta):
    return np.einsum("...i,ij,...j->...", delta, gram, delta)


def planar(gram, delta):
    if (abs(gram[1, 2]) > 1e-12
            or not np.allclose(gram, gram[[0, 2, 1]][:, [0, 2, 1]], atol=1e-12, rtol=0)):
        raise ValueError("No common planar reader")
    face = gram[:2, :2].copy()*2
    face[0, 0] /= 2
    if np.linalg.eigvalsh(face).min() <= 0:
        raise ValueError("Degenerate planar ruler")
    return np.stack([distances(face, delta[..., [0, j]]) for j in (1, 2)])


def predict(gram, delta, scale, lag):
    d = planar(gram, delta)*scale
    return np.sqrt((1+d)/((1+1j*lag)**2+d)).prod(axis=0)


def compare(data, marks, stats):
    """One length and the pilot lag. Score the full arrays including reversals."""
    first, flips, later, reversed_later, ix = survey.paired_screen.measurements(data)
    lag = survey.paired_screen.lag(first[ix[0], 0])
    scale = survey.paired_screen.moments(first[ix[2], 0], lag)[0]
    unit = marks[ix[2]]-marks[ix[0]]
    delta = marks[:, None, :]-marks[ix]
    reversed_delta = marks-marks[ix[-1], [0, 2, 1]]
    observed = survey.paired_screen.moments(first, lag)[0]/scale
    a, b = stats["single"], stats["double"]
    p = stats["p"]
    gram = ruler(a*p*(1-p)+b*p*p, unit)

    def worst(x):
        return float(np.max(abs(x)))

    axial = marks[ix[1]]-marks[ix[0]]
    if axial[0] == 0:
        raise ValueError("No horizontal reading")
    # Invert the horizontal length without the neutral arrival probability.
    h, l, r = axial
    ratio = 8*(observed[ix[1], 0]-(l*l+r*r+h*(l+r))/2)/h**2-5
    return dict(gram=gram, unit=unit, scale=scale, lag=lag,
                axial=axial, optical_ratio=ratio,
                distances=worst(distances(gram, delta)-observed),
                uniform=worst(distances(ruler(a+b, unit), delta)-observed),
                all_starts=worst(distances(ruler(stats["all_starts"], unit), delta)-observed),
                first=worst(predict(gram, delta, scale, lag)-first),
                later=worst(predict(gram, delta, scale, 2*lag)-later),
                reversed_first=worst(predict(gram, reversed_delta, scale, lag)-flips),
                reversed_later=worst(predict(gram, reversed_delta, scale, 2*lag)-reversed_later),
                wrong_order=worst(predict(gram, delta[:, -1], scale, lag)-flips))


def run():
    data = survey.screen_inputs.read()
    pairs, marks = joined(data)
    stats = moments(pairs, marks)
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, homes=data["observers"], stats=stats,
                test=compare(data, marks, stats))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
