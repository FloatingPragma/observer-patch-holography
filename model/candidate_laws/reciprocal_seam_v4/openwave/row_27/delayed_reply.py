"""Private replies between contacts, on the two-message live colour survey."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import live_tags as e

OUT = Path(__file__).with_suffix(".json")
SENDS = (0, 5)


def delayed(k, phase, j, tag, wait=4):
    """Forward and return contrasts, with H holding just the recorded match.

    As in live_tags, the tag switch subtracts a blank and the return
    subtracts a disabled reply. The unscored tag and every miss are pooled.
    The other reply averages to a blank even before the recorded decision.
    """
    if wait not in range(6):
        raise ValueError("choose a reply within the next five writes")
    send = SENDS[j]
    turn, stop = send + 2, send + 11
    plan = e.cone(stop, turn)
    rho = e.start(k)
    for n in range(stop + 1):
        edges, dropped = plan[n]
        for edge in edges:
            rho = e.gate(rho, edge, phase if n == 1 else 1)
        if n == send:
            rho = e.label(rho, "D", tag)
        elif n in (*SENDS, 11) and n != stop:
            rho = e.clear(rho, "D")
        if n == turn:
            # This is the unnormalised matched branch. Its trace remains
            # part of the contrast. H now carries a locally replaced blank.
            rho = e.hit(rho, "H")
            forward = e.tr(rho)
        elif n in (2, 7):
            rho = e.clear(rho, "H")
        if n == turn + wait:
            # Independent private bit chosen NOW, after this write's gates.
            rho = e.label(rho, "H", True)
        if n == stop:
            return forward, e.tr(e.hit(rho, "D"))
        rho = e.clear(rho, dropped)
    raise AssertionError("no return")


def panel(k, phase, wait):
    out = {}
    for i in (1, 2):
        f, c = delayed(k, phase, i - 1, True, wait)
        blank, b = delayed(k, phase, i - 1, False, wait)
        assert blank == F(1, 3)
        out.update({f"F{i}": f, f"B{i}": b, f"C{i}": c})
    return out


def slacks(alpha, beta, wait=4):
    """Elapsed time in D units on each causal leg, t_H(h) = alpha*h + beta."""
    if alpha <= 0:
        raise ValueError("clock must increase")
    return (
        [alpha * (d + 2) + beta - d for d in SENDS],
        [d + 11 - alpha * (d + 2 + wait) - beta for d in SENDS],
    )


def ceiling(alpha):
    """Largest reciprocal lower travel time compatible with a given rate."""
    forward, back = slacks(alpha, 0)
    # A common offset adds to all forward legs and subtracts from the others.
    return F(min(forward) + min(back)) / 2


def latencies(src, dst):
    return [e.trace_front(src, dst, j, j + 10) - j for j in range(5)]


def ask_g(k, phase, send, scramble):
    """D retests its own X at send+6. All H replies are averaged."""
    stop = send + 6
    plan = e.cone(stop, -1)  # no retained H test
    rho = e.start(k)
    for n in range(stop + 1):
        edges, dropped = plan[n]
        for edge in edges:
            rho = e.gate(rho, edge, phase if n == 1 else 1)
        if n == stop:
            return e.tr(e.hit(rho, "D"))
        if n == send:
            rho = e.label(rho, "D", True)
        elif n in SENDS:
            rho = e.clear(rho, "D")
        if n in (2, 7):
            rho = e.clear(rho, "H")
        if scramble and n == stop - 1:
            rho = e.clear(rho, "G")
        rho = e.clear(rho, dropped)
    raise AssertionError("no D test")


def relay(k, phase):
    # First H reply on a blank send. Discard the other message.
    rho = e.clear(e.start(k), "D")
    rho = e.gate(e.gate(rho, "DG", phase), "GH")
    rho = e.hit(rho, "H")
    rho = e.gate(rho, "GI")
    # D is replaced at 5, so the earlier D branch can be traced out.
    rho = e.gate(e.clear(rho, "D"), "DG")
    rho = e.label(rho, "H", True)
    hg = e.tr(e.hit(e.gate(rho, "GH"), "G"))
    assert hg == F(1, 9)
    plain = [ask_g(k, phase, d, False) for d in SENDS]
    scrambled = [ask_g(k, phase, d, True) for d in SENDS]
    assert all(x > y for x, y in zip(plain, scrambled, strict=True))
    return dict(H6_G7=hg, D6_D11=plain, D6_D11_scrambled=scrambled)


def report():
    raw = e.OUT.read_bytes()
    prior = json.loads(raw)
    assert prior["manifest_sha256"] == e.reg.DIGEST
    trials = []
    for row in prior["trials"]:
        k, phase = row["k"], row["phase"]
        slow = panel(k, phase, 4)
        assert slow == {name: F(x) for name, x in row["observed"].items()}
        assert min(slow.values()) > 0
        trials.append(dict(k=k, phase=phase, observed=slow, relay=relay(k, phase)))
    late = panel(2, 1, 5)
    assert not any(late[k] for k in ("B1", "B2", "C1", "C2"))
    return dict(
        scope="Simulated causal comparisons. Conditional upper bound, no measured length.",
        registration={
            a: prior[a] for a in ("run", "seed", "release", "manifest_sha256")
        },
        endpoints={s: prior["holders"][s] for s in "DH"},
        live_tags_sha256=sha256(raw).hexdigest(),
        messages=[
            dict(D_send=d, H_test=d + 2, H_private=d + 6, D_test=d + 11) for d in SENDS
        ],
        trials=trials,
        after_contact_control_k2_phase1=late,
        earliest_DH_lags_by_send_residue=latencies("D", "H"),
        earliest_HD_lags_by_send_residue=latencies("H", "D"),
        sharp_endpoint_example=dict(
            alpha=1, beta=F(3, 2), causal_legs=slacks(1, F(3, 2)), L=ceiling(1)
        ),
        relay_G=prior["holders"]["G"],
        sharp_relay_example=dict(H_rate=1, G_rate=1, offsets=[0, 0], L=2),
        inferred_distance=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
