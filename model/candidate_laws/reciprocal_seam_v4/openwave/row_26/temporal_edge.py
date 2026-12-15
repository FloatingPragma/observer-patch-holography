"""Read a parity contrast from one observer and control for correlations with I."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ..row_27 import live_tags as t

OUT = Path(__file__).with_suffix(".json")
J = F(1, 3)
TAU = ({t.ID: (1, 0)}, 1)


def prepare(p, pair):
    # Identity spectators and a uniform product lottery on the chosen pair.
    if not 0 <= p <= F(1, 2):
        raise ValueError("product range")
    a = F(3, 4) * (1 + p)
    b = F(3, 4) * (1 - 3 * p)
    n = 4 * p.denominator
    return t.reduced({t.ID: (int(n * a), 0), t.swap(t.ID, pair): (int(n * b), 0)}, n)


def hidden(p):
    # GI or HI with classical choice forgotten before the first visit.
    (x, n), (y, m) = prepare(p, "GI"), prepare(2 * J - p, "HI")
    out = {}
    for key, (v, w) in x.items():
        t.add(out, key, 2 * m * v, 2 * m * w)
    for key, (v, w) in y.items():
        t.add(out, key, n * v, n * w)
    return t.reduced(out, 3 * n * m)


def sign(rho, edge="GH"):
    d, n = rho
    tr = t.tr(({t.swap(p, edge): v for p, v in d.items()}, n))
    return (t.tr(rho) - tr) / 2


def channel_at_three(rho, reset):
    first = t.clear(t.gate(rho, "DG"), "D")
    second = t.gate(first, "GH")
    third = t.gate(t.clear(second, "I") if reset else second, "GI")
    return first, second, t.clear(third, "I")


def measure(rho, reset=False):
    first, second, through = channel_at_three(rho, reset)
    # H's first read can be deferred. H has no gate until 7. Relabel
    # old H as X, inject the independent uniform replacement at H.
    d, n = through

    def store_h(p):
        wires = list(t.swap(p, "HX"))
        h, x = map(t.ID.index, "HX")
        wires[h], wires[x] = wires[x], wires[h]
        return "".join(wires)

    held = ({store_h(p): v for p, v in d.items()}, n)
    late = t.gate(t.clear(t.gate(held, "DG"), "D"), "GH")
    m = (1 - sign(late, "HX")) / 2
    return dict(
        active_odd=sign(first),
        second_pair_odds=[sign(second, k) for k in ("GH", "GI", "HI")],
        after_GI=sign(through),
        match=m,
        estimate=J - 16 * (m - J),
    )


def trial_tag(rho):
    # Keep I unaltered, even in the adversarial trials.
    first = t.clear(t.gate(rho, "DG"), "D")
    second = t.clear(t.gate(first, "GH"), "H")
    r = t.label(second, "G", True)
    for edge in ["GI", "DG", "GH"]:
        r = t.gate(r, edge)
    return F(3, 2) * t.tr(t.hit(r, "H"))


def calibrate():
    # Uniform I and H at 2. Sign the G launch and test at H7.
    r = t.label(TAU, "G", True)
    for edge in ["GI", "DG", "GH"]:
        r = t.gate(r, edge)
    return F(3, 2) * t.tr(t.hit(r, "H"))


def report():
    raw = t.OUT.read_bytes()
    reg = json.loads(raw)
    t.reg.verify(json.loads(t.reg.OUT.read_bytes()))
    assert reg["manifest_sha256"] == t.reg.DIGEST
    a = calibrate()
    rows = []
    for d in (F(-1, 8), F(0), F(1, 8)):
        p = J + d
        ordinary = J + F(4, 3) * d
        target = prepare(ordinary, "GH")
        rival = hidden(p)
        native = measure(target)
        counterfeit = measure(rival)
        restored = measure(rival, True)
        assert native["match"] == counterfeit["match"]
        assert restored["estimate"] == counterfeit["active_odd"] == J
        assert native["estimate"] == native["active_odd"]
        rows.append(
            dict(
                ordinary_p=ordinary,
                hidden_p=p,
                ordinary=native,
                hidden=counterfeit,
                replace_I=restored,
                ordinary_edge_change_in_log_two=2 * (native["match"] - J) / a,
            )
        )
    return dict(
        scope="H equality at 2 and 7. Fixed parity algebra, no physical area assignment.",
        manifest_sha256=t.reg.DIGEST,
        live_tags_sha256=sha256(raw).hexdigest(),
        polarization_gain=a,
        calibration=2 / a,
        comparisons=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
