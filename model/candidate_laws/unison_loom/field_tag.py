"""Can the remote loop reports identify three hidden magnitude bits at home 0?"""
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.special import logsumexp, ndtr, ndtri

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_weave.continuity import endpoints
from . import reader
from .law import BOOKINGS, HERE
from .score import WINDOW
from .sweep import oriented

BITS = (np.arange(8)[:, None] >> np.arange(2, -1, -1)) & 1
BIN = 2.**-32


def mask(z, slots):
    """Produce the whole candidate panel. Separate the integer answer key."""
    if len(set(slots)) != 3 or np.any(z[slots] == 0):
        raise ValueError("expected three nonzero contrasts")
    u = 2*ndtr(abs(z[slots]))-1
    if np.any(u >= 1):
        raise ValueError("unresolved upper tail")
    bits = np.floor(2*u).astype(int)
    w = (np.floor((u-.5*bits)/BIN)+.5)*BIN
    keep = np.ones(len(z), dtype=bool)
    keep[slots] = False
    candidates = np.empty((8, len(z)))
    candidates[:, keep] = z[keep]
    candidates[:, slots] = np.sign(z[slots])*ndtri((1+w+.5*BITS)/2)
    return candidates, int(bits @ [4, 2, 1])


def predict(mesh, candidate, flux, *, force=True):
    """No delivery, hidden word, later openings, readings, code or sign tape."""
    u = reader.pulses(ports.H[mesh.port], candidate)
    e = np.zeros_like(u)
    out = []
    for f in flux:
        means, grad = reader.loops_and_gradient(mesh, u)
        out.append(means)
        e += f[:, None, None]*reader.Y - (reader.H*grad if force else 0)
        u = u @ reader.drift(e)
    return np.stack(out)


def distances(info):
    c, _ = oriented(info)
    graph = csr_matrix(c.T @ c < 0)
    return shortest_path(graph, indices=info["faces"][0],
                         directed=False, unweighted=True).min(axis=0).astype(int)


def scores(raw, means, distance):
    """One independent four-coordinate report per corner per active write."""
    earlier = np.arange(len(raw))[:, None] < distance[None, :]
    if not np.all(means[:, earlier] == means[0][earlier]):
        raise ValueError("early dependence")
    out = []
    for d in range(distance.max()+1):
        members = distance == d
        prediction = means[:, :, members]
        spread = np.ptp(prediction, axis=0)
        arrivals = np.flatnonzero(np.any(spread > 0, axis=(1, 2)))
        errors = prediction-raw[:, members]
        loglik = -reader.S/2*np.sum(errors**2, axis=(1, 2, 3))
        weights = loglik-logsumexp(loglik)
        out.append(dict(corners=int(members.sum()), first_difference=int(arrivals[0])
                        if len(arrivals) else None, log_weights=weights.tolist()))
    return out


def trial(key):
    info, tape, _, receipts = receive(HERE/"records"/key)
    if receipts != json.loads((HERE/"manifest.json").read_bytes())[key]["receipts"]:
        raise ValueError("different delivery")
    mesh = reader.layout(info)
    slots = endpoints(info)[0][0]
    distance = distances(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    code = words[mesh.pair[:, 0], :WINDOW, mesh.slot[:, 0]].T
    flux = code//3 % 3-code//27
    z = np.sqrt(reader.S)*(tape["lo"][0]-tape["hi"][0])/2
    candidates, truth = mask(z, slots)
    means = np.stack([predict(mesh, row, flux) for row in candidates])
    blind = np.stack([predict(mesh, row, flux, force=False) for row in candidates])
    if not np.all(blind[:, :, distance > 0] == blind[0][:, distance > 0]):
        raise ValueError("remote dependence without loop force")
    shell = scores(tape["rate"][:WINDOW], means, distance)

    # The answer key and unmasked replay are only used after the scores exist.
    trigger = (words//27 != words//3 % 3).any(axis=2).T
    native = reader.replay(info, tape, trigger, stop=WINDOW)["loop"]
    error = np.max(abs(predict(mesh, z, flux)-native))
    if error > 1.e-10:
        raise ValueError("native means disagree")
    return dict(active_sha256=receipts[0]["active_sha256"], writes=len(flux),
                appointments=info["partners"][0], truth=truth, shells=shell,
                native_max=float(error), midpoint_max=float(np.max(abs(means[truth]-native))),
                early_invariant=True, force_off_invariant=True)


def randomization(table, truth):
    """Upper tail, counting all assignments including equality with the observed."""
    scores = np.array([0.])
    observed = 0.
    maps = []
    for row, word in zip(table, truth, strict=True):
        scores = (scores[:, None]+row).ravel()
        observed += row[word]
        best = np.flatnonzero(row == np.max(row))
        maps.append(int(best[0]) if len(best) == 1 else None)
    tail = int(np.count_nonzero(scores >= observed))
    return dict(true_log_score=float(observed), gain_over_uniform=float(observed+len(table)*np.log(8)),
                map_words=maps, correct=sum(a == b for a, b in zip(maps, truth, strict=True)),
                tail_count=tail, assignments=int(scores.size), p=tail/scores.size)


def panel(rows):
    truth = [row["truth"] for row in rows]
    n = len(rows[0]["shells"])
    out = []
    for d in range(n):
        rings = [row["shells"][d] for row in rows]
        result = randomization(np.array([r["log_weights"] for r in rings]), truth)
        out.append(dict(distance=d, corners=rings[0]["corners"], **result,
                        family_p=min(1., n*result["p"])))
    return dict(words=truth, shells=out)


def run():
    data = {k: trial(k) for k in (f"L{l}-{s}" for l, s in BOOKINGS)}
    manifest = json.loads((HERE/"manifest.json").read_bytes())
    omit = max(data, key=lambda k: manifest[k]["writes"])
    out = dict(omit=omit, trials=data)
    for name, level in (("L1", 1), ("L2", 2), ("shorter", 2)):
        rows = [v for k, v in data.items() if k.startswith(f"L{level}-")
                and (name != "shorter" or k != omit)]
        out[name] = panel(rows)
    return out


if __name__ == "__main__":
    (HERE/"field_tag.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
