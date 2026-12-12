"""An exact scale comparison for one local circuit and two static controls."""

from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.integral_area import star

HERE = Path(__file__).resolve().parent
PIXEL = Q("1.6309682414")


def controls():
    """Unit area radius. Drop 4π in each volume and area."""
    u = sp.Symbol("u", real=True)
    out = []
    for name, q, r, lam in [
        ("hemisphere", sp.cos(u), sp.sin(u), 3),
        ("product quotient", sp.cos(u), sp.Integer(1), 1),
    ]:
        # Unit-speed proper radial coordinate. For the quotient, 0 to π/2
        # represents one half of the double. Its end at 0 is identified.
        assert sp.simplify(q.diff(u, 2) + 2 * r.diff(u) / r * q.diff(u) + lam * q) == 0
        assert sp.simplify(q.diff(u, 2) - q * (-2 * r.diff(u, 2) / r - lam)) == 0
        assert (
            sp.simplify(
                q.diff(u) * r.diff(u) / r
                - q * ((1 - r.diff(u) ** 2 - r * r.diff(u, 2)) / r**2 - lam)
            )
            == 0
        )
        k = -q.diff(u).subs(u, sp.pi / 2)
        a = r.subs(u, sp.pi / 2) ** 2
        v = sp.integrate(q * r**2, (u, 0, sp.pi / 2))
        assert lam * v == k * a
        out.append(
            dict(
                control=name,
                gravity_squared_times_area_over_4pi=str(k * k * a),
                strip_over_4pi=str(v),
                squared_ratio=str(9 * v * v / a**3),
                Lambda_area_over_4pi=str(lam * a),
            )
        )
    return out


def bracket(N, p, pixel):
    """Minimum allowed optical radius in Planck lengths. Use Archimedean rational bounds."""

    def sixth(pi):
        return p * p * (N * pixel / (4 * pi)) ** 3

    low, high = sixth(Q(355, 113)), sixth(Q(333, 106))
    m = 10**8
    a, b = (
        sp.integer_nthroot(int(low * m**6), 6)[0],
        sp.integer_nthroot(int(high * m**6), 6)[0] + 1,
    )
    assert Q(a, m) ** 6 <= low <= high < Q(b, m) ** 6
    return Q(a, m), Q(b, m)


def record():
    stamp = star.record()
    src = Path(star.__file__).with_name("star.json")
    assert stamp == json.loads(src.read_text())
    entry = stamp["level202"]
    x = tuple(sorted(entry["launch"]))
    assert x == (star.pilot.HOME, 1597151119)
    _, cols, n, depth, _, _, graph, *_ = star.pilot.geometry()
    partners = []
    for edge, sign in entry["signed_rim"]:
        e = tuple(edge)
        if e == x:
            continue
        _, held, delta = star.pilot.book(graph, e)
        touching = [j for j, col in enumerate(cols) if e in col]
        assert len(touching) == 2 and max(depth[j] for j in touching) <= 1
        back = next(star.pilot.direct(cols, n, delta, 1))[x] / delta[e]
        first = Q(dict((tuple(k), v) for k, v in entry["first"])[e])
        assert back == first and back * sign < 0
        partners.append(
            dict(
                edge=list(e),
                spectators=held,
                reciprocal=str(back),
                disjoint=not bool(set(e) & set(x)),
            )
        )
    assert len(partners) == 5 and sum(p["disjoint"] for p in partners) == 3
    count = 20 * 4**202
    weight = Q(entry["weights"][0])
    share = 2 * weight / count
    lo, hi = bracket(count, share, PIXEL)
    return dict(
        release=stamp["release"],
        manifests=stamp["manifests"],
        inner_reading_sha256=sha256(src.read_bytes()).hexdigest(),
        calling_edge=list(x),
        weight=str(weight),
        partners=partners,
        pixel=str(PIXEL),
        proposed_area_share=str(share),
        minimum_optical_radius_bracket=list(map(str, [lo, hi])),
        approximate_limits=list(map(float, [lo, hi])),
        controls=controls(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
