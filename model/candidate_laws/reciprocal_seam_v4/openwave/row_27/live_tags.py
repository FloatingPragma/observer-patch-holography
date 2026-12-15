"""Two identifiable round trips through the continuing nine-holder colour release."""

from fractions import Fraction as F
import json
from pathlib import Path

from . import live_range as guide
from ..row_26 import seven_registration as reg

OUT = Path(__file__).with_suffix(".json")
# Each column is a permutation divided by 3**10. X is a contraction
# index representing a private random ray, never a tenth physical holder.
ID = "ABCDEFGHIX"
LAYERS = (("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB"))


def swap(p, edge):
    a, b = edge
    return p.translate(str.maketrans(a + b, b + a))


def reduced(d, scale):
    return {k: v for k, v in d.items() if v != (0, 0)}, scale


def add(d, k, a, b):
    x, y = d.get(k, (0, 0))
    d[k] = x + a, y + b


def gate(rho, edge, phase=1):
    """Conjugate by (I+iS)/(1+i). Zero phase selects the incoherent control."""
    d, scale = rho
    a, b = map(ID.index, edge)
    t = str.maketrans(edge, edge[::-1])
    out = {}
    for p, (x, y) in d.items():
        if p[a] == ID[a] and p[b] == ID[b]:
            add(out, p, 2 * x, 2 * y)
            continue
        q = list(p)
        q[a], q[b] = q[b], q[a]
        r = "".join(q)
        add(out, p, x, y)
        add(out, r.translate(t), x, y)
        if phase:
            add(out, p.translate(t), -phase * y, phase * x)
            add(out, r, phase * y, -phase * x)
    return reduced(out, 2 * scale)


def clear(rho, sites):
    """Trace out holders, returning an independent uniform colour at each."""
    d, scale = rho
    for s in sites:
        i = ID.index(s)
        out = {}
        for p, (x, y) in d.items():
            if p[i] == s:
                add(out, p, 3 * x, 3 * y)
            else:
                add(out, swap(p, s + p[i]), x, y)
        d, scale = reduced(out, 3 * scale)
    return d, scale


def label(rho, site, tag):
    # Tag versus uniform, averaged with the matching hidden ray.
    rho = clear(rho, site + "X")
    if not tag:
        return rho
    d, scale = rho
    out = {}
    for p, (x, y) in d.items():
        add(out, p, -x, -y)
        add(out, swap(p, site + "X"), 3 * x, 3 * y)
    return reduced(out, 4 * scale)


def hit(rho, site):
    d, scale = rho
    return clear(({swap(p, site + "X"): v for p, v in d.items()}, scale), site + "X")


def tr(rho):
    d, scale = rho
    x = y = 0
    for p, (a, b) in d.items():
        seen = set()
        n = 0
        for s in p:
            if s not in seen:
                n += 1
                while s not in seen:
                    seen.add(s)
                    s = p[ID.index(s)]
        x += 3**n * a
        y += 3**n * b
    assert not y
    return F(x, scale * 3 ** len(ID))


def start(k):
    return reduced({ID: (6 + k, 0), swap(ID, "GH"): (6 - 3 * k, 0)}, 8)


def cone(stop, turn):
    # Work backwards from the receiver and the far record. A replacement
    # closes its incoming wire. A joint quantity depends on both questions.
    need = set("D")
    plan = {}
    for n in range(stop, -1, -1):
        dropped = set(ID[:-1]) - need
        if n in (0, 5, 11) and n != stop:
            need.discard("D")
        if n in (2, 7) and n != turn:
            need.discard("H")
        if n == turn:
            need.add("H")
        edges = []
        if n:
            for edge in LAYERS[(n - 1) % 5]:
                if need.intersection(edge):
                    need.update(edge)
                    edges.append(edge)
        plan[n] = edges, "".join(sorted(dropped))
    return plan


def run(k, index, tag=True, phase=1, erase_memory=False):
    """Forward and returning match differences. tag=False gives the blank row.

    k=6p. Phase +1 is v4, 0 and -1 are checks on the first DG turn.
    Each independent earlier label is averaged. In particular, there
    is a fresh uniform colour after the unscored H turn on either result.
    """
    if index not in (0, 1) or phase not in (1, -1, 0) or k not in (1, 2, 3):
        raise ValueError("unregistered dial")
    send = 5 * index
    turn = send + 2
    stop = send + 11
    plan = cone(stop, turn)
    rho = start(k)
    for n in range(stop + 1):
        edges, dropped = plan[n]
        for edge in edges:
            rho = gate(rho, edge, phase if n == 1 else 1)
        if n == send:
            rho = label(rho, "D", tag)
        elif n == turn:
            rho = hit(rho, "H")
            leg = tr(rho)
            rho = label(rho, "H", True)
        elif n == stop:
            return leg, tr(hit(rho, "D"))
        elif n in (0, 5, 11):
            rho = clear(rho, "D")
        elif n in (2, 7):
            rho = clear(rho, "H")
        rho = clear(rho, dropped)
        if n == 2 and erase_memory:
            rho = clear(rho, "G")
    raise AssertionError("missing read")


def panel(k, phase=1, erase_memory=False):
    result = {}
    for j in (0, 1):
        f, c = run(k, j, phase=phase, erase_memory=erase_memory)
        a, b = run(k, j, tag=False, phase=phase, erase_memory=erase_memory)
        assert a == F(1, 3)
        result.update({f"F{j + 1}": f, f"B{j + 1}": b, f"C{j + 1}": c})
    return result


def invert(readings):
    """Infer the source and phase. C2 is deliberately not accessed."""
    a, b = readings["B1"], readings["B2"]
    f = 6 * readings["F2"]
    g = 36 * (197 * a + 1488 * b) / 1685
    if min(f, g) <= 0:
        raise ValueError("no calibration")
    z = 589824 * (b - a) / (1685 * g)
    u = F(2, 3) * (readings["F1"] / readings["F2"] - 1)
    d = z - 2 * u
    phase = (2048 + 4932 * u - 1023 * z - 147456 * readings["C1"] / g) / 248
    return dict(
        forward_gain=f,
        return_gain=g,
        initial_odd=F(1, 3) + d,
        phase=phase,
        first_active_gh_odd=F(1, 3) + d / 2,
        dg_odd_after_two=F(1, 3) + z / 4,
        consistency=u - d * phase,
        predicted_C2=g * (110592 + 9545 * z) / 9437184,
    )


def trace_front(sender, receiver, source, stop):
    """First possible causal influence. Entries are local record marks."""
    known = {sender}
    for n in range(source + 1, stop + 1):
        for a, b in LAYERS[(n - 1) % 5]:
            if a in known or b in known:
                known.update((a, b))
        if receiver in known:
            return n
    return None


def report():
    data = json.loads(reg.OUT.read_bytes())
    reg.verify(data)
    endpoints = {i: guide.HOMES[i] for i in ID[:-1]}
    times = []
    for send in (0, 5):
        t = trace_front("D", "H", send, send + 2)
        end = trace_front("H", "D", t, t + 9)
        times.append(dict(D_send=send, H_turn=t, D_return=end))
    trials = []
    for phase in (1, 0, -1):
        for k in (1, 2, 3):
            obs = panel(k, phase)
            recovered = invert(obs)
            assert recovered["initial_odd"] == F(k, 6)
            assert recovered["phase"] == phase and recovered["consistency"] == 0
            assert recovered["predicted_C2"] == obs["C2"]
            trials.append(dict(k=k, phase=phase, observed=obs, decoded=recovered))
    return dict(
        scope="Simulated colour contacts. The last two phase settings are controls. No calibrated light, proper delay or acceleration.",
        run=reg.RUN,
        release=reg.RELEASE,
        seed=data["seed"],
        manifest_sha256=reg.DIGEST,
        holders=endpoints,
        flux_thirds=guide.launch(0, 0),
        timing=times,
        trials=trials,
        extra_reset_at_G_2=[panel(k, erase_memory=True) for k in (1, 2, 3)],
        physical_shell_volume=None,
        physical_clock_shift=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
