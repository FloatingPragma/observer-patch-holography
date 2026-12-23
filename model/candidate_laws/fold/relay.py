"""Serial comparisons. A single unresolved bearing lives at the common owner."""

from dataclasses import dataclass
from fractions import Fraction as Q

from .law import X, Z, dot, scale, compete, publish, read, rechart, ports
from .instrument import P, calibration

AB, BC = (6, 0), (6, 3)


def combine(base, other):
    """Multiply oriented transverse components, add longitudinal components."""
    x, y, z = base
    u, v, w = other
    weight = 1 + z * w
    assert weight > 0
    tip = tuple(Q(t, weight) for t in (x * u - y * v, x * v + y * u, z + w))
    assert dot(tip, tip) == 1
    return tip


def orient(d, s):
    x, y, z = d
    return x, s * y, s * z


def dual(d, r):
    x, y, z = d
    return scale(r, (x, -y, z))


@dataclass(slots=True)
class Home:
    owner: int
    tip: tuple | None


class Desk:
    """The delivery service has no preparation table."""

    def __init__(self, geo, seed, reverse=False, setting=P):
        self.g, self.seed, self.reverse, self.setting = geo, seed, reverse, setting
        self.cal = calibration()
        self.pages = []

    def issue(self, key, which, r, d):
        offer, _ = compete((self.seed, key, len(self.pages)), r, d, self.reverse)
        v = scale(offer, (1,) + (0,) * 11)
        signals, hist = publish(self.g.mesh, {key: (v, v)}, self.setting, self.reverse)
        if not signals:
            assert not any(hist.values())
            return None
        owners, words = signals[key]
        assert owners == self.g.desk[key]
        pair = tuple(
            rechart(w, self.g.mesh[2][i, key[0]], ports)
            for i, w in zip(owners, words, strict=True)
        )
        assert pair[0] == pair[1]
        assert all(read(book) == {key: pair} for book in hist.values())
        slot, answer = self.cal[pair[0]]
        assert slot == 0 and answer == offer
        self.pages.append((key, which, hist))
        return answer


def join(desk, key, centre, leaf):
    assert {centre.owner, leaf.owner} == set(desk.g.desk[key])
    s = desk.issue(key, ("ZZ", Z), scale(leaf.tip[2], centre.tip), Z)
    if s is not None:
        centre.tip = combine(centre.tip, orient(leaf.tip, s))
        leaf.tip = None
    return s


def release(desk, key, centre, role, physical, frame, last=False):
    assert centre.owner in desk.g.desk[key] and role in desk.g.desk[key]
    d = orient(physical, frame)
    r = centre.tip if last else scale(centre.tip[2], Z)
    h = desk.issue(key, (role, physical), r, d)
    if h is not None:
        centre.tip = None if last else combine(centre.tip, dual(d, h))
    return h


def turn(v):
    """Proper half-turn exchanging X and Z."""
    x, y, z = v
    return z, -y, x


def through(desk, b, c, s, axes):
    assert (b.owner, c.owner) == desk.g.desk[BC]
    # Only the previously compared axis has a single-tip response.
    t = desk.issue(BC, ("XX", X), scale(dot(X, scale(b.tip[2], Z)), c.tip), X)
    assert t in (-1, 1)
    # The next singleton Z is perpendicular to the new parity axis.
    u = desk.issue(BC, ("B", Z), scale(dot(Z, X), X), Z)
    assert u in (-1, 1)
    if axes is None:
        # The other registered schedule resolves two joint parities.
        # Each owner uses its own remaining direction exactly once.
        for home, axis in ((b, X), (c, Z)):
            answer = release(desk, BC, home, home.owner, axis, 1, last=True)
            assert answer in (-1, 1)
        return
    d, e = axes
    physical = (t * d[0], t * d[1], d[2])
    q = orient(physical, s)
    x, y, z = b.tip
    contrast = t * c.tip[0]
    r = desk.issue(BC, ("A-at-B", physical), (contrast * x, contrast * y, z), q)
    assert r in (-1, 1)
    # Contract the actual measured leaf, transport through XX and release B.
    rem = combine(b.tip, dual(q, r))
    b.tip = None
    c.tip = combine(turn(c.tip), orient(turn(rem), t))
    c.tip = turn(combine(c.tip, dual(turn(Z), u)))
    last = orient(e, s * u)
    k = desk.issue(BC, ("C", last), c.tip, last)
    assert k in (-1, 1)
    c.tip = None


def run(desk, a, b, c, axes, flip=False):
    """A fixed crossed programme. None requests the joint parity readout."""
    if b.tip != X:
        raise ValueError("The common owner must supply X")
    if axes is not None and len(axes) != 2:
        raise ValueError("Expected two terminal directions")
    for d in (a.tip, b.tip, c.tip, *(axes or ())):
        if (
            type(d) is not tuple
            or len(d) != 3
            or any(type(k) not in (int, Q) for k in d)
            or dot(d, d) != 1
        ):
            raise ValueError("Expected a rational unit direction")

    s = join(desk, AB, b, a)
    if s is None:
        return
    assert a.tip is None
    if flip:
        x, y, z = b.tip
        b.tip = -x, -y, z
    through(desk, b, c, s, axes)
