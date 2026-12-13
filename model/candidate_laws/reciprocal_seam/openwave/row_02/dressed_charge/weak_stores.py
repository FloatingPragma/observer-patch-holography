"""Cross the four outcomes of two ordinary openings against the local idle service."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import expm1, log, sqrt
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..enclosure.transport.transfer.birth import measure as birth

copies = birth.trace.copies
LEFT, RIGHT = copies.CONTACTS
BRIDGE = copies.BRIDGE
ROUTE = (LEFT, BRIDGE, RIGHT, BRIDGE, LEFT, BRIDGE)
SEED = 79044661258205
TRIALS = 2**22
OUT = Path(__file__).with_suffix(".json")


def reference():
    raw = copies.OUT.read_bytes()
    source = json.loads(raw)
    opening = birth.OUT.read_bytes()
    assert birth.run() == json.loads(opening)
    assert source["contacts"] == [list(LEFT), list(RIGHT)]
    assert source["bridge"] == list(BRIDGE)
    assert source["manifest_sha256"] == birth.pair.native.l.MANIFEST
    terms = [[x.left, x.right, x.flux, *x.collar, int(2*x.amplitude)]
             for x in repair_terms(6, 0)]
    assert terms == birth.pair.apparatus()[1]
    stock = {int(k): v for k, v in source["separated"]["initial"].items()}
    assert (stock[RIGHT[0]], CHARGE_THIRDS[6], CHARGE_THIRDS[5]) == (6, -3, -3)
    stock[RIGHT[0]] = 5
    info = {key: source[key] for key in ("lead", "release", "run", "manifest_sha256")}
    return stock, dict(**info, copies_sha256=sha256(raw).hexdigest(),
                       opening_sha256=sha256(opening).hexdigest())


def apply(stock, current, edge, term):
    x, y = edge
    assert term.prior_flux == current[edge]
    shift = term.flux - term.prior_flux
    assert CHARGE_THIRDS[term.left] - CHARGE_THIRDS[stock[x]] == shift
    assert CHARGE_THIRDS[term.right] - CHARGE_THIRDS[stock[y]] == -shift
    stock[x], stock[y], current[edge] = term.left, term.right, term.flux
    return shift


def exchange(stock, current, edge):
    x, y = edge
    return apply(stock, current, edge, swap_term(stock[x], stock[y], current[edge]))


def paths(initial, arm, mask, *, route=True, collars=True):
    """Return all terminal words. The two mask bits toggle order and coin."""
    stock = initial.copy()
    current = dict.fromkeys((LEFT, BRIDGE, RIGHT), 0)
    if arm:
        shift = exchange(stock, current, BRIDGE)
        assert shift == 0
    active, idle = (RIGHT, LEFT) if arm else (LEFT, RIGHT)
    quiet, = repair_terms(*(stock[i] for i in idle))
    assert quiet.collar is None and quiet.amplitude == 1
    quiet_shift = apply(stock, current, idle, quiet)
    assert quiet_shift == 0
    assert (stock[idle[0]], stock[idle[1]]) == (5, 0)
    words = {}
    for term in repair_terms(*(stock[i] for i in active)):
        labels, writes = stock.copy(), current.copy()
        shift = apply(labels, writes, active, term)
        coin, contrast = term.collar
        move = int(term.right == 5)
        assert shift == 3*move
        original = 2*move + coin
        history = []
        if arm and route:
            history = [exchange(labels, writes, edge) for edge in ROUTE]
        sign = 1
        if arm and mask & 2:
            history.append(exchange(labels, writes, LEFT))
            sign = -1
        if arm and mask & 1:
            coin ^= 1
        flags = [(coin, contrast), None]
        if arm and not collars:
            flags.reverse()
        word = (tuple(sorted(labels.items())), tuple(writes.values()), tuple(flags))
        key = original ^ (mask if arm else 0)
        words[key] = (word, sign*F(term.amplitude), original, history)
    assert len(words) == 4 and sum(v[1]**2 for v in words.values()) == 1
    return words


def hidden(control, arm, index):
    """Normalized remaining records, including any independently held copy."""
    move, coin = divmod(index, 2)
    blank, right, left, both = np.eye(4, dtype=complex)
    local = right if arm else left
    if control == "idle":
        return blank
    if control == "local":
        return local
    if control == "one_term":
        return local if move and coin else blank
    if control == "shared":
        return both
    if control == "steering":
        return both if move else blank
    if control == "phase":
        return (1j if move else 1)*blank
    if control == "partial":
        return (.8*blank + .6*local) if move else blank
    raise ValueError(control)


def visibility(stock, control, **options):
    """For row i and column j read X+iY on the selector after matching i to j."""
    values = np.zeros((4, 4), complex)
    for mask in range(4):
        a = paths(stock, 0, mask, **options)
        b = paths(stock, 1, mask, **options)
        for i in range(4):
            u, x, left, _ = a[i]
            v, y, right, _ = b[i]
            assert left == i and right == i ^ mask
            f, g = hidden(control, 0, left), hidden(control, 1, right)
            if u == v:
                values[i, right] = float(2*x*y/(x*x+y*y))*np.vdot(f, g)
    return values


def lower_x(bright, total):
    """Simultaneous one-sided bounds for the 16 X contrasts on the primary run."""
    if not 0 <= bright <= total:
        raise ValueError("Invalid selector counts")
    if total == 0:
        return 0.
    t = log(32/.01)
    if bright == total:
        return max(0., 1 + 2*expm1(-t/total))
    return max(0., 2*(bright/total - sqrt(t/(2*total))) - 1)


def distances(overlap, weights):
    """Upper bound on each trace distance to the unselected opposite ensemble."""
    if any(w < 0 for w in weights) or sum(weights) != 1:
        raise ValueError("Use the full opposite ensemble")
    return [sqrt(max(0., 1-sum(w*z*z for w, z in zip(weights, row, strict=True))))
            for row in overlap]


def counts(rng, contrasts):
    # Separate copies per basis and mask. Every copy has one terminal order and coin.
    out = []
    for mask in range(4):
        row = {}
        for name, quadrature in (("x", contrasts.real), ("y", contrasts.imag)):
            p = [(1 + sign*quadrature[i, i ^ mask])/8 for i in range(4) for sign in (1, -1)]
            row[name] = rng.multinomial(TRIALS, p).reshape(4, 2).tolist()
        out.append(row)
    return out


def bounds(samples):
    overlaps = np.zeros((4, 4))
    for mask, sample in enumerate(samples):
        for i, (bright, dark) in enumerate(sample["x"]):
            overlaps[i, i ^ mask] = lower_x(bright, bright+dark)
    # Use the worst entry on either axis. No knowledge of the opposite weights needed.
    z = float(overlaps.min())
    d = sqrt(1-z*z)
    return dict(overlap_min=round(z, 12), width_factor=round(d, 12),
                rms_sum_factor=round(d/z, 12) if z else None,
                design_width_sixth=round(d/6, 12))


def run():
    if not __debug__:
        raise RuntimeError("Run the observer checks with assertions enabled")
    stock, source = reference()
    rng = np.random.default_rng(SEED)
    native = visibility(stock, "idle")
    np.testing.assert_array_equal(native, np.ones((4, 4)))
    samples = counts(rng, native)
    controls = {}
    for control in ("local", "one_term", "shared", "steering", "phase", "partial",
                    "without_route", "without_collars"):
        if control.startswith("without"):
            z = visibility(stock, "idle", route=control != "without_route",
                           collars=control != "without_collars")
        else:
            z = visibility(stock, control)
        controls[control] = dict(x=z.real.tolist(), y=z.imag.tolist())
    return dict(source=source, contacts=[list(LEFT), list(RIGHT)], bridge=list(BRIDGE),
                term_order=["stay0", "stay1", "move0", "move1"],
                routing_writes=[paths(stock, 1, 0)[i][3] for i in range(4)],
                seed=SEED, trials_per_mask_and_basis=TRIALS,
                selector_counts_plus_minus=samples, confidence_99=bounds(samples),
                exact_controls=controls, lower_price=None,
                scope="One coherent opening on replicas. Local support versus idle only.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
