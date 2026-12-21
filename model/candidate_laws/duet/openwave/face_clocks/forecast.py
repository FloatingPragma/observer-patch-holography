"""Return frequencies and first moments from the two-level instrument at 6."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.second_visit import visit
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
HOMES = (0, 1, 5, 6, 15)
PEERS = (0, 1, 5, 15)
PLACES = ("near", "far")


def real(x):
    assert abs(x.imag) < 1e-12
    return float(x.real)


def panel(values, arm, sign, *, erase=False, veto=False, gain=1.0):
    """Gain scales the 6–16 offers only. Veto rejects even harmless approvals."""
    assert arm in PLACES and sign in (1, -1) and gain > 0
    assert not veto or arm == "far"
    r, w, d = visit.filters(values, 0)
    u = visit.conjugate(visit.turn(sign))
    t = visit.TRACE
    initial = u @ visit.GROUND
    if erase:
        # Dephase after each answer before any joint turn.
        r = np.diag(t) @ r
        w = np.diag(t) @ w
    start = (w + r) @ initial
    # Weights in units of 1/1200 before any control normalization.
    total = 165 + 30 * (gain - 1)
    f = 25 / total
    h = 13 * d / total
    drop = 2 * gain if arm == "near" or veto else 0
    correction = {
        0: h * (u.conj().T @ r - 2 * r),
        15: -2 * h * r,
        16: -drop * h * r,
    }
    k = (1 - f) * (w + r) + sum(correction.values())
    resolvent = visit.inverse(k)
    ends = np.stack((f * t, h * t @ r, 2 * h * t @ r, drop * h * t @ r))
    visit.check(ends.sum(axis=0) + t @ k, t)
    success = ends[0] @ resolvent

    def run(x):
        y = resolvent @ x
        stop = ends @ y
        visit.check(stop.sum(), t @ x)

        def middle(op):
            return real(success @ op @ y / stop[0])

        q6 = middle(k)
        q = {6: q6}
        ticks = {6: middle(k - (1 - f) * w)}
        shared, shared_ticks, incidence, reconstructed = {}, {}, {}, {}
        for j in PEERS:
            # Contacts shared with 6, apart from the face used as a marker.
            base = 55 if j in (0, 15) else 0
            z = base / total * (w + r)
            adjust = correction.get(j, 0)
            shared[j] = middle(z + adjust)
            incidence[j] = (base + 25) / total
            # Questions that do not touch 6 can occur before each of
            # the q6 intervening questions and also before the end.
            rest = (165 - base - 25) / total * (q6 + 1)
            q[j] = shared[j] + rest
            shared_ticks[j] = middle(d * z + adjust)
            ticks[j] = shared_ticks[j] + d * rest
            ratio = (q[j] - shared[j]) / (1 + q6) + incidence[j]
            visit.check(ratio, 165 / total)
            reconstructed[j] = ratio
        visit.check(q[0] - q[15], ticks[0] - ticks[15])
        return dict(
            weight=real(t @ x),
            outcomes=[real(v / (t @ x)) for v in stop],
            end_ready=real(f * t @ r @ y / stop[0]),
            questions=[q[j] for j in HOMES],
            ticks=[ticks[j] for j in HOMES],
            shared=list(shared.values()),
            shared_ticks=list(shared_ticks.values()),
            incidence=list(incidence.values()),
            relative=list(reconstructed.values()),
        )

    return dict(all=run(start), ready=run(r @ initial), wait=run(w @ initial))


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    values = visit.Reading(
        **json.loads(visit.OUT.read_text())["calibration"]["readings"]
    )
    panels = {}
    for sign in (1, -1):
        near, far = (panel(values, arm, sign) for arm in PLACES)
        assert same(near, panel(values, "far", sign, veto=True))
        control = panel(values, "near", sign, gain=2)
        erased = panel(values, "near", sign, erase=True)
        panels[str(sign)] = dict(
            near=near, far=far, double_6_16=control["all"], erased=erased["all"]
        )
    return dict(
        homes=list(HOMES),
        peers=list(PEERS),
        exits=["F", "0", "15", "16"],
        panels=panels,
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print({a: data["panels"]["1"][a]["all"] for a in PLACES})
