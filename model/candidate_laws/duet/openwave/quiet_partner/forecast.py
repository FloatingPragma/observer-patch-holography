"""Loss, waiting and the incoming polarization at observer 6."""

import json
from math import cos, pi, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.face_clocks import settle as board
from model.candidate_laws.duet.openwave.second_visit import visit
from model.candidate_laws.duet.quantum.instrument import event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
RANGES = {
    "1": (1, 1),
    "2": (2, 2),
    "3-4": (3, 4),
    "5-8": (5, 8),
    "9+": (9, None),
    "all": (1, None),
}


def hazards():
    """Use units of 1/1200. A joint approval includes stable or unfunded actions."""
    sim = board.opening(1, 12)[0]
    assert [
        f
        for f, homes in enumerate(sim.face_homes)
        if 6 in homes and {10, 12}.intersection(homes)
    ] == [4]
    rates = [
        sim.readiness_amplitudes(sim.store_levels(h))[0][0 if h == 0 else 4]
        for h in range(20)
    ]
    before = veto = questions = quiet = 0.0
    for op, weight in board.SETTINGS:
        homes = sim.actors(op)
        mass = float(weight * 1200)
        ok = prod(rates[h] for h in homes)
        if {0, 6}.intersection(homes):
            before += mass * ok
        if 6 in homes:
            questions += mass
            assert 12 not in homes
            if 10 in homes:
                assert 0 not in homes and op.kind == "face" and op.index == 4
                veto += mass * (1 - ok)
        if homes == (10, 15) and op.kind == "load":
            quiet += mass * ok
    visit.check(
        [questions, quiet, veto],
        [165, 26 * rates[15] ** 2, 25 * (1 - rates[6] * rates[15] ** 4)],
    )

    # Check the scalar contrast against the upper matrices on this board.
    def incoming(pair, bit):
        op = event(sim, pair, bit)
        port = int(sim.mesh.port[op.index])
        return law.pulse(port, (2 * bit - 1) * pi / 6)[3:, 3:].conj().T

    z = np.diag([-1.0, 1.0])
    c = cos(pi / 6)
    image = sum(u @ z @ u.conj().T for u in (incoming((10, 15), b) for b in (0, 1))) / 2
    visit.check(image, c * z)
    projections = [2 * abs(incoming((6, 15), b)[1, 1]) ** 2 - 1 for b in (0, 1)]
    visit.check(projections[0], projections[1])
    return dict(
        before=before,
        veto=veto,
        question=questions,
        quiet=quiet,
        projection=float(projections[0]),
        cosine=c,
    )


def factors(h, source, blind):
    """Probability of no prior face 4 and contrast multipliers per waiting gap."""
    assert source in (10, 12)
    rate = h["quiet"] if source == 10 else 0.0
    loss = rate * (1 - h["cosine"])
    before = h["before"] + int(blind) * h["veto"]
    p = h["before"] / before
    initial = before / (before + loss)
    step = h["question"] / (h["question"] + loss)
    return p, initial, step


def panel(h, source, sign, blind):
    v = visit.Reading(**json.loads(visit.OUT.read_text())["calibration"]["readings"])
    r, w, d = visit.filters(v, 0)
    visit.check(h["quiet"], 26 * d**2)
    u = visit.conjugate(visit.turn(sign))
    x = u @ visit.GROUND
    a = 13 * d / h["question"]
    b = (25 / h["question"]) if blind else 0.0
    live = (1 - b) * (r + w) + a * (u.conj().T @ r - 4 * r)
    strict = 2 * a * visit.TRACE @ r
    visit.check(visit.TRACE @ live + 1.5 * strict, (1 - b) * visit.TRACE)
    keep, first, step = factors(h, source, blind)

    def tail(n, attenuation):
        # Strict at or after question n, weighted by attenuation^age.
        k = attenuation * live
        value = (
            keep
            * attenuation
            * strict
            @ visit.inverse(k)
            @ np.linalg.matrix_power(k, n - 1)
            @ x
        )
        visit.check(value.imag, 0)
        return float(value.real)

    def total(lo, hi, attenuation=1.0):
        return tail(lo, attenuation) - (0 if hi is None else tail(hi + 1, attenuation))

    bins = {}
    for name, (lo, hi) in RANGES.items():
        p = total(lo, hi)
        weighted = total(lo, hi, step)
        excess = h["projection"] * first * weighted / p
        bins[name] = dict(
            strict=p, tag4=(1 + excess) / 2, omit_prior=(1 + excess / first) / 2
        )
    for field in ("strict", "tag4"):

        def mass(group):
            return group["strict"] * (1 if field == "strict" else group[field])

        visit.check(sum(mass(bins[k]) for k in bins if k != "all"), mass(bins["all"]))
    if not blind:
        visit.check(bins["all"]["strict"], 2 / 3)
    return dict(keep_prelaunch=keep, prior=first, step=step, bins=bins)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    h = hazards()
    panels = {}
    for source in (10, 12):
        arms = {}
        for name, blind in (("all", False), ("without_face4", True)):
            signs = {str(s): panel(h, source, s, blind) for s in (1, -1)}
            pooled = {}
            for k in RANGES:
                groups = [row["bins"][k] for row in signs.values()]
                denom = sum(g["strict"] for g in groups)
                pooled[k] = dict(
                    strict=denom / 2,
                    tag4=sum(g["strict"] * g["tag4"] for g in groups) / denom,
                )
            arms[name] = dict(signs=signs, pooled=pooled)
        panels[str(source)] = arms
    for arm in arms:
        for k in RANGES:
            p, q = (panels[s][arm]["pooled"][k] for s in ("10", "12"))
            visit.check(p["strict"], q["strict"])
            assert p["tag4"] < q["tag4"]
    return dict(hazards=h, panels=panels)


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
    print(data["hazards"])
    for s, arms in data["panels"].items():
        for k, rows in arms.items():
            print(s, k, rows["pooled"])
