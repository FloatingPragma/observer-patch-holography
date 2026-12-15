"""Which spatial descriptions fit the ten and twenty-one length comparisons?"""

import argparse
import json
from math import log, sqrt

import numpy as np

from . import relay

# Three panels, 21 paths, three turns, plus and minus rates.
ERROR = 2*sqrt(log(2*378/.01)/(2*relay.TRIALS))+1e-12
FIRST = ("GD", "GH", "GI", "DH", "DI", "HI")
# Trial identification by reciprocal port numbers. DF tests a false antipode.
MATE = {"C": "H", "E": "I", "F": "D"}


def reading(record, error=ERROR):
    a = np.asarray(record["counts"])
    if (a.shape != (3, 3) or a.dtype.kind not in "iu" or np.any(a < 0)
            or np.any(a > relay.TRIALS) or np.any(a.sum(axis=1) != relay.TRIALS)):
        raise ValueError("Need every plus, minus and zero count")
    r, q, h = (a[:, 0].astype(float)-a[:, 1])/relay.TRIALS
    if r <= error:
        raise ValueError("Unresolved reference sign")
    y = (4*q-h)/5
    values = [(9-15*(y+dy)/(r+dr))/4 for dy in (-error, error) for dr in (-error, error)]
    if max(values)+1e-12 < 0:
        raise ValueError("Negative squared distance")
    return np.array([max(0., min(values)-1e-12), max(values)+1e-12])


def key(a, b):
    return "".join(sorted((a, b), key=relay.NAMES.index))


def predict(six):
    """Only original paths enter. Try reversing all three directions."""
    if set(six) != set(FIRST):
        raise ValueError("Require the six training paths alone")
    out = {}
    for pair in relay.PAIRS:
        if pair in FIRST:
            continue
        a, b = pair
        i, j = MATE.get(a, a), MATE.get(b, b)
        if i == j:
            out[pair] = 4*six["G"+i]
        elif i == "G" or (a in MATE and b in MATE):
            out[pair] = six[key(i, j)]
        else:
            out[pair] = 2*(six["G"+i]+six["G"+j])-six[key(i, j)][::-1]
    return out


def matrix(lengths, tips):
    gram = np.empty((len(tips), len(tips), 2))
    for i, a in enumerate(tips):
        for j, b in enumerate(tips):
            diag = lengths["G"+a]
            gram[i, j] = diag if i == j else (
                diag+lengths["G"+b]-lengths[key(a, b)][::-1])/2
    return gram.mean(axis=2), np.linalg.norm(np.ptp(gram, axis=2)/2)+1e-12


def volume(lengths, tips):
    """Volume of the tetrahedron with G and three tips from its face lengths."""
    centre, radius = matrix(lengths, tips)
    eig = np.linalg.eigvalsh(centre)
    if eig[0] <= radius:
        raise ValueError("No resolved three-dimensional volume")
    return np.sqrt([np.prod(eig-radius), np.prod(eig+radius)])/6


def folds(lengths):
    """Predict both Euclidean gluings from the two boundaries sharing GHI."""
    if set(lengths) != set(FIRST) | {"GF", "HF", "IF"}:
        raise ValueError("Need the nine boundary lengths without DF")
    face, radius = matrix(lengths, "HI")
    gap = np.linalg.eigvalsh(face)[0]-radius
    if gap <= 0:
        raise ValueError("Unresolved common face")
    vector, error = {}, {}
    for tip in "DF":
        rows = np.stack([(lengths["G"+tip]+lengths["G"+a]-lengths[key(a, tip)][::-1])/2
                         for a in "HI"])
        vector[tip] = rows.mean(axis=1)
        error[tip] = np.linalg.norm(np.ptp(rows, axis=1)/2)+1e-12

    def product(a, b):
        x, y = vector[a], vector[b]
        u, v = np.linalg.solve(face, x), np.linalg.solve(face, y)
        delta = (error[a]*(np.linalg.norm(y)+error[b])+error[b]*np.linalg.norm(x)
                 +np.linalg.norm(x)*radius*np.linalg.norm(v))/gap
        return u @ y+np.array([-1, 1])*(delta+1e-12)

    h = [lengths["G"+a]-product(a, a)[::-1] for a in "DF"]
    if np.min(h) <= 0:
        raise ValueError("Unresolved height")
    middle = lengths["GD"]+lengths["GF"]-2*product("D", "F")[::-1]
    shift = 2*np.sqrt(h[0]*h[1])
    return dict(same=middle-shift[::-1], opposite=middle+shift)


def excludes_plane(lengths):
    """Sufficient condition for excluding a complete simply connected space form in 2D."""
    if any(max(abs(np.sqrt(lengths["G"+t])-1)) > .01 for t in "DHIC"):
        return False
    spans = {}
    for pair in ("DH", "DI", "HI", "DC", "IC", "HC"):
        x, y = pair
        drift = sum(max(abs(np.sqrt(lengths["G"+t])-1)) for t in (x, y))
        spans[pair] = np.sqrt(lengths[pair])+np.array([-1, 1])*(drift+1e-12)
    return all(low <= spans[pair][0] <= spans[pair][1] <= high
               for pairs, low, high in ((("DH", "DI", "HI"), 1.69, 1.72),
                                        (("DC", "IC"), 1.04, 1.07),
                                        (("HC",), 1.99, 2.01))
               for pair in pairs)


def analyse(rows):
    if set(rows) != set(relay.PAIRS):
        raise ValueError("Missing or repeated station pairs")
    layers, _ = relay.registration()
    for pair, row in rows.items():
        if row["stop"] != relay.first_path(layers, *pair)[0]:
            raise ValueError("Wrong receiver stop")
    six = {pair: reading(rows[pair]) for pair in FIRST}
    predicted = predict(six)
    lengths = dict(six, **{pair: reading(rows[pair]) for pair in predicted})
    misses = [k for k, (l, h) in predicted.items() if h < lengths[k][0] or l > lengths[k][1]]
    first, second = volume(six, "DHI"), volume(lengths, "CEF")
    alternatives = folds({p: lengths[p] for p in (*FIRST, "GF", "HF", "IF")})
    lo, hi = lengths["DF"]
    matches = [k for k, (l, h) in alternatives.items() if h >= lo and l <= hi]
    return dict(misses=misses, excludes_plane=excludes_plane(lengths), squared=lengths,
                predictions=predicted, first_volume=first, second_volume=second,
                compatible_volumes=first[0] <= second[1] and first[1] >= second[0],
                alternatives=alternatives, matches=matches)


def replay(raw=False):
    rng = np.random.default_rng(relay.SEED)
    panels = {}
    for label, kwargs in (("ordinary", {}), ("reversed", dict(reverse=True)),
                          ("reduced", dict(angle=np.pi/6))):
        rows = relay.survey(rng, **kwargs)
        panels[label] = analyse(rows)
        if raw:
            panels[label]["records"] = rows
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(replay(parser.parse_args().raw), default=lambda x: x.tolist(), indent=2))
