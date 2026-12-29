"""Signed pages of Janus Normals in the public twelve-direction chart."""
from ..janus import network
from ..janus.split_reader.directed import TABLE, transition
from ..janus.split_reader.turn import weights


def signed(page):
    q, w, _, _ = page
    return network.pole(q, w)


def classify(triple):
    """Three table distances followed by the sign of (p cross v) dot r."""
    transition(triple)
    p, v, r = map(signed, triple)
    det = weights(v, p, r)[1]
    return TABLE[p][v], TABLE[p][r], TABLE[v][r], (det > 1e-8)-(det < -1e-8)
