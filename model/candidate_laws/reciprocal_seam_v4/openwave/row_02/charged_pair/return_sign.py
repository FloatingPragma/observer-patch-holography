"""On the received charge, compare an exchange sign with two possible references."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import fork, level_202 as guide

D, C, A = guide.PATH[:3]
B = guide.REF
SECOND = 1557804876
FORK = (1, 9, 0, 1, 9, 0, 9, 1)
STOP = 25


def source(tree, fields, chart):
    setup, s = guide.prepare(tree, fields, chart["opening"], reserved=(SECOND,))
    gates = json.loads((guide.HERE / "phase-aperture.json").read_bytes())["gateways"]
    opening, = [v for a, b, *v in gates if (a, b) == (D, SECOND)]
    assert opening == [5, 24, 18, -3]
    target = sum(e if i == D else -e for i, j, e in setup["exterior"]
                 if {i, j} == {D, SECOND})
    reports = []
    for t in guide.repair_terms(0, 6, target+3):
        reports.append([t.collar[0], t.left, t.flux-t.prior_flux, float(t.amplitude**2)])
        if t.left == 4:
            t = guide.swap_term(t.left, t.right, t.flux)
        assert (t.left, t.right, t.flux) == (5, 4, target)
    assert sum(r[-1] for r in reports) == 1 and opening[-1] in {r[2] for r in reports}
    setup.update(second_opening=opening, second_incoming=target+3, second_strict=reports)
    return setup, s


def book(s, indices, route):
    """Transpose the endpoints. Every intermediate label returns."""
    for k in [*route, *route[-2::-1]]:
        indices = s.swaps[k, indices]
    return indices


def returns(s, indices, rho, *, gain=1.):
    """Propagate the eight received alternatives at once through all seven settings."""
    labels = np.array(s.words)[:, [s.owners.index(a) for a in (C, A, B, D)]]
    ix = np.flatnonzero((labels == 5).sum(axis=1) == 2)
    assert len(ix) == 54 and np.isin(s.swaps[list(FORK)][:, ix], ix).all()
    lookup = {int(i): j for j, i in enumerate(ix)}
    entries = [lookup[i] for i in indices]
    returned = (labels[ix, 0] == 5) & (labels[ix, 3] == 5)
    assert returned[entries].all()
    cost = np.diag(s.electric[ix])
    gates = {}
    for j in set(FORK):
        h = s._generator([j])[np.ix_(ix, ix)]
        gates[j] = expm(-1j*(cost+gain*(h-cost)))
    v = np.repeat(np.eye(len(ix), dtype=complex)[None, :, entries], len(fork.PHASES), axis=0)
    for n, j in enumerate(FORK, 1):
        v = gates[j] @ v
        if n in (1, 4, 5):
            occupied = labels[ix, int(n == 4)] == 5
            v[:, occupied] *= fork.PHASES[:, None, None]
    hit = v[:, returned]
    rates = np.sum((hit @ rho)*hit.conj(), axis=(1, 2)).real
    return np.round(rates, 11).tolist()


def compare(s, fields, side, indices, rho):
    # Bring the received lower to C and its companion to A.
    home = book(s, indices, list(range(1, 8+side)))
    home = book(s, home, list(range(2, 9-side)))
    vacant = guide.PATH[8+side]
    assert all(s.words[k][s.owners.index(vacant)] == 0 for k in home)
    other = book(s, home, [9, *range(1, 8+side)])
    # The central code sign is minus on both weak singles, plus on a vacancy.
    turn = np.array([1. if s.words[k][s.owners.index(A)] == 4 else -1. for k in home])
    rotated = turn[:, None]*rho*turn
    outward = [fields[1], -fields[-1], -fields[0]]
    plus = fork.prediction(outward)
    p = round(float(np.trace(rho).real), 11)
    occupations = [sum(rho[i, i].real for i, k in enumerate(home)
                       if s.words[k][s.owners.index(a)] == 4) for a in (A, B)]
    banks = [returns(s, home, rho), returns(s, home, rotated), returns(s, other, rho)]
    ratios = [fork.harmonic(row)/(plus*p) for row in banks]
    assert abs(plus) > .005 and p > .05 and max(abs(z.imag) for z in ratios) < 1e-7
    return dict(hit=p, outward=outward, upper=np.round(occupations, 11).tolist(),
                probabilities=banks, ratios=np.real(ratios).round(8).tolist(),
                half=returns(s, home, rho, gain=.5))


def read(mounted=False):
    chart, tree = guide.wiring(mounted)
    data = Path(guide.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    first = json.loads(data)
    raw = Path(guide.send_line.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    assert sha256(raw).hexdigest() == first["launch_sha256"]
    assert chart["manifest_sha256"] == first["manifest_sha256"]
    rows = {r["field"]: r for r in json.loads(raw)["panels"]}
    panels = []
    for record in first["panels"]:
        row = rows[record["field"]]
        setup, s = source(tree, record["fields"][:-1], chart)
        assert setup["fields"] == record["fields"]
        panel = dict(field=row["field"], flat=record["flat"], **setup)

        def after(stop, indices, rho):
            if stop == STOP:
                panel.update(compare(s, setup["fields"], row["lower_start"], indices, rho))

        guide.release(s, chart["layers"], row, on_hit=after)
        panels.append(panel)
    return dict(source_sha256=sha256(data).hexdigest(), second=SECOND, junction=[C, A, B, D],
                stop=STOP, panels=panels, electron_identified=False)


if __name__ == "__main__":
    guide.push.m.cli(read, __file__)
