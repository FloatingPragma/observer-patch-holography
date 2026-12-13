"""Reorder the visits themselves. A separate undriven release dates the last acknowledgement."""

from collections import deque
from functools import cache
import json
from math import exp, pi, sin
from pathlib import Path
import numpy as np

from .. import read as pulse
from .....record_ball.recovery.vacuum.ray.reply import read as reply
from .....record_ball.recovery.vacuum.ray.recurrence.commits import records

HERE = Path(__file__).resolve().parent
S = records.SOURCE
HOME = records.ROOT
APERTURE = reply.scale.tr.ray.marker.FIELD / "manifest.json"
PRECISION = 10**10
HORIZON = 3000


def paths():
    native = json.loads(records.FILE.read_bytes())
    journal = records.native(native)
    _, ports, _, _ = records.geometry()
    central = [HOME] + journal["path"]
    route = central[: central.index(S) + 1]
    _, a, b, j = pulse.ball.path(None)["sites"]
    assert a == HOME and all(x != j for x, _, _ in ports[a])
    probe = [a, b, j]
    for links in [route, probe]:
        for x, y in zip(links, links[1:]):
            assert any(k == y and s != 3 for k, _, s in ports[x])
            assert any(k == x and s != 3 for k, _, s in ports[y])
    assert len(route) == 45
    return route, probe


def relay(c, j, variance, blocked=False):
    """The first local contrast activates the reply. Neither trigger is handed an age."""
    incoming = reply.responses(c, 71, j, 8)
    outgoing = reply.responses(c, j, 71, 8)
    decision = []
    for x in incoming:
        delta = exp(-2 * variance / 729) * sin(-6 * float(x) / 27) / 6
        decision.append(delta)
        if abs(delta) > 1e-5:
            break
    assert max(map(abs, decision[:-1])) + 2e-6 < 1e-5 < abs(delta) - 2e-6
    hit = reply.scale.tr.ball.swap_term(5, 3)
    assert hit.flux == 4
    answer = []
    for y in outgoing:
        value = 0 if blocked else hit.flux * float(y) * delta
        answer.append(value)
        if abs(value) > 1e-7:
            break
    if abs(value) <= 1e-7:
        return None
    assert max(map(abs, answer[:-1])) + 8e-8 < 1e-7 < abs(value) - 8e-8
    return dict(
        contact=j,
        receiver=[round(x, 14) for x in decision],
        sender=[round(x, 14) for x in answer],
    )


class Pilot:
    """Same directed line for departure and return marks. No elapsed count input."""

    def __init__(self, route):
        self.line = deque([None] * (len(route) - 2) + ["start"])
        self.open = False
        self.readings = {}
        c = reply.scale.ground.setup()[2]
        self.faces = [[(i, int(s)) for i, s in enumerate(row) if s] for row in c.T]
        self.edges = [[(i, int(s)) for i, s in enumerate(row) if s] for row in c]
        self.e = [0] * len(self.edges)
        self.e[71] = -3
        self.b = [0] * len(self.faces)
        self.den = 1

    def step(self, park=False):
        if self.open and not park:
            self.b = [
                9 * x - sum(self.e[k] * s for k, s in face)
                for x, face in zip(self.b, self.faces, strict=True)
            ]
            self.e = [
                9 * x + sum(self.b[j] * s for j, s in edge)
                for x, edge in zip(self.e, self.edges, strict=True)
            ]
            self.den *= 9
        tag = self.line.popleft()
        self.line.append(None)
        if tag == "start":
            self.open = True
        elif tag:
            assert self.open
            self.readings[tag] = self.e[71] * PRECISION // self.den

    def report(self, tag):
        assert self.line[-1] is None
        self.line[-1] = tag

    def finish(self):
        while any(self.line):
            self.step()
        return self.readings


def physical(
    word,
    h,
    relays,
    route,
    probe,
    dwell=False,
    fail=None,
    omit=False,
    reverse_phase=False,
):
    """A visit receives its predecessor's result before any next operation."""
    g = pulse.step.rec.START @ pulse.step.frame()
    history = []
    elapsed = 0
    pilot = Pilot(route) if fail is None else None

    def advance():
        nonlocal elapsed
        elapsed += 1
        if pilot is not None:
            pilot.step(park=omit and elapsed == len(route))

    def forward(chain):
        for _ in chain[1:]:
            advance()

    previous = None
    for k in word:
        colour = int(k in "34")
        # The first enrolled copy carries the request, the reverse carries its flag.
        forward(probe)
        conjugate = reverse_phase and k in "24"
        passed, changed = pulse.operators(colour, 2 * pi - h if conjugate else h)
        if conjugate:
            same = pulse.operators(colour, h)
            for a, b in zip((passed, changed), same, strict=True):
                np.testing.assert_allclose(a, b.conj(), atol=1e-14, rtol=0)
        a, b = g @ passed.T, g @ changed.T
        reject = float(np.linalg.norm(b) ** 2)
        assert abs(np.linalg.norm(g) ** 2 - np.linalg.norm(a) ** 2 - reject) < 1e-13
        forward(probe[::-1])
        if k == fail:
            return dict(stop=k, date=elapsed, prob=reject)
        g = a
        if dwell and previous == 0 and colour == 1:
            advance()
        forward(route)
        signal = relays[colour]
        if signal is None:
            return dict(stop="no reply", after=k)
        for vector in (signal["receiver"], signal["sender"]):
            for _ in vector[1:]:
                advance()
        forward(route[::-1])
        if pilot is not None:
            pilot.report(k)
        p = float(np.linalg.norm(g) ** 2)
        sign = pulse.step.rec.signs(pulse.ball.marginal(g) / p)[0]
        history.append(
            dict(
                flag=k,
                returned=elapsed,
                sign=round(float(sign), 13),
                survival=round(p, 13),
                first_failure=round(reject, 15),
            )
        )
        previous = colour
    if pilot is not None:
        readings = pilot.finish()
        for row in history:
            row["pilot_floor"] = readings[row["flag"]]
            stamp = decode(row["pilot_floor"])
            assert stamp == [row["returned"] - int(omit)]
            row["free_age"] = stamp[0]
    return history


def experiments(word, h, relays, route, probe):
    runs = physical(word, h, relays, route, probe)
    delayed = physical(word, h, relays, route, probe, dwell=True)
    assert [row["sign"] for row in runs] == [row["sign"] for row in delayed]
    first = [physical(word, h, relays, route, probe, fail=k) for k in word]
    assert abs(sum(row["prob"] for row in first) + runs[-1]["survival"] - 1) < 1e-12
    assert all(
        f["stop"] == r["flag"] and f["date"] < r["returned"]
        for f, r in zip(first, runs, strict=True)
    )
    if word in ("13", "1234"):
        miss = physical(word, h, relays, route, probe, omit=True)
        assert miss[-1]["free_age"] + 1 == runs[-1]["returned"] == miss[-1]["returned"]
    return runs, delayed


@cache
def watch():
    # This sender alone holds the undriven comparison. The decoder sees its signed reading.
    chart = json.loads(APERTURE.read_bytes())
    assert (
        chart["ticks"] == HORIZON
        and chart["initial_face_field"] == 0
        and chart["field_step"] == "1/3"
    )
    rec = records.recurrence
    c, adj = rec.aperture(chart)
    q = [0] * 27
    for j, s in c[71]:
        q[j] = 3 * s
    old = [0] * 27
    u = -3
    den = 1
    readings = [-3 * PRECISION]
    for _ in range(HORIZON):
        u = 9 * u + sum(s * q[j] for j, s in c[71])
        den *= 9
        readings.append(u * PRECISION // den)
        old, q = (
            q,
            [
                12 * q[i] + sum(q[j] for j in near) - 81 * old[i]
                for i, near in enumerate(adj)
            ],
        )
    return readings


def decode(value):
    # One signed mean difference. Include the rounding of each entry.
    return [
        n for n, y in enumerate(watch()) if abs(y - value) <= PRECISION // 10**6 + 2
    ]


def audit():
    route, probe = paths()
    ray = reply.scale.ground.ray
    src = json.loads((pulse.HERE / "record.json").read_bytes())
    bank = json.loads((reply.scale.ground.HERE / "record.json").read_bytes())
    assert (
        src["manifests"][bank["run"]]
        == bank["manifest"]
        == json.loads(records.FILE.read_bytes())["manifest_sha256"]
    )
    c = reply.scale.ground.setup()[2]
    relays = [relay(c, item["edge"], item["variance"]) for item in bank["passive"]]
    old = json.loads((reply.HERE / "record.json").read_bytes())
    for response, item in zip(relays, old["rows"], strict=True):
        assert response["contact"] == item["contact"]
        assert abs(response["sender"][-1] - item["sender_double_difference"]) < 1e-14
    assert relay(c, 51, bank["passive"][0]["variance"], True) is None
    test = []
    dates = set()
    for station in src["stations"]:
        h = station["h"]
        orders = {}
        for word in pulse.ORDERS:
            live, control = experiments(word, h, relays, route, probe)
            nominal = [1] + [row["survival"] for row in live]
            np.testing.assert_allclose(
                nominal, station["kept_per_start"][word], atol=1e-11, rtol=0
            )
            orders[word] = dict(
                active=live, switch_wait=[r["returned"] for r in control]
            )
            dates.update(x["returned"] for x in live + control)
        for left, right in [("13", "31"), ("1324", "1234")]:
            assert (
                orders[left]["active"][-1]["returned"]
                == orders[right]["active"][-1]["returned"]
            )
            assert orders[left]["switch_wait"][-1] > orders[right]["switch_wait"][-1]
        assert orders["13"]["active"] == orders["1324"]["active"][:2]
        mirrored = {}
        for word in ("1234", "1324"):
            changed = physical(word, h, relays, route, probe, reverse_phase=True)
            for previous, new in zip(orders[word]["active"], changed, strict=True):
                for key in ("returned", "free_age", "pilot_floor"):
                    assert previous[key] == new[key]
                for key in ("sign", "first_failure", "survival"):
                    assert abs(previous[key] - new[key]) < 2e-13
            mirrored[word] = dict(
                flags=[k for k in word if k in "24"],
                returns=[r["free_age"] for r in changed],
                signs=[r["sign"] for r in changed],
                survival=changed[-1]["survival"],
            )
        test.append(
            dict(setting_from=station["owner"], h=h, orders=orders, conjugate=mirrored)
        )
    # On a replica stop one free step early while keeping both O messages.
    dates.update((193, 387))
    free = reply.responses(c, 71, 71, max(dates))
    readings = []
    transit = len(route) - 1
    for final in sorted(dates):
        begin = transit
        stop = final + transit
        number = -3 * free[stop - begin]
        value = number * PRECISION // 1
        assert decode(value) == [final]
        for program in test:
            for order in program["orders"].values():
                for row in order["active"]:
                    if row["returned"] == final:
                        assert row["pilot_floor"] == value
        separation, other = min(
            (abs(value - y), i) for i, y in enumerate(watch()) if i != final
        )
        assert separation > 2 * (PRECISION // 10**6 + 2)
        readings.append(
            dict(
                owner=S,
                stamp=final,
                contrast_floor=value,
                other=other,
                other_gap_floor=separation - 1,
            )
        )
    return dict(
        release=bank["release"],
        run=bank["run"],
        manifest=bank["manifest"],
        survey=ray.marker.digest(records.FILE),
        command=ray.marker.digest(pulse.HERE / "record.json"),
        response=ray.marker.digest(reply.HERE / "record.json"),
        route=route,
        probe=probe,
        activations=relays,
        programs=test,
        scale=PRECISION,
        watch=readings,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(audit(), indent=2))
