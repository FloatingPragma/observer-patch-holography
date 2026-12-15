"""Independent three-colour simulation of the six first signed matches."""

import numpy as np

from . import tag_triangle as tri

VISITS = (("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB"))
FIRST = {"CD": 4, "DC": 4, "DI": 3, "ID": 6, "CI": 8, "IC": 9}
MIX = np.eye(3) / 3


def contrast(k, edge, stop, ray):
    """Propagate tag minus blank on actual ket and bra axes, with GH diagonal."""
    send, receive = edge
    need = {receive}
    plan = []
    for tick in reversed(range(stop)):
        for pair in VISITS[tick % 5]:
            if need.intersection(pair):
                plan.append((pair, need.copy()))
                need.update(pair)

    # Equal colours with probability 1-k/3, otherwise uniformly distinct.
    gh = np.diag(np.where(np.eye(3), (1 - k / 3) / 3, k / 18).ravel())
    sites = list("GH" + send)
    rho = np.kron(gh, np.outer(ray, ray) - MIX)
    for pair, keep in reversed(plan):
        # Two untouched independent uniform colours stay uniform.
        if set(pair).intersection(sites):
            for site in pair:
                if site not in sites:
                    sites.append(site)
                    rho = np.kron(rho, MIX)
            n = len(sites)
            assert n <= 5
            i, j = map(sites.index, pair)
            a = rho.reshape([3] * (2 * n))
            b = a + 1j * a.swapaxes(i, j)
            rho = (b - 1j * b.swapaxes(n + i, n + j)) / 2
        for site in sorted(set(sites) - keep):
            n = len(sites)
            i = sites.index(site)
            rho = np.trace(rho.reshape([3] * (2 * n)), axis1=i, axis2=n + i)
            sites.remove(site)
        rho = rho.reshape(3 ** len(sites), -1)
    if receive not in sites:  # The idle receiver remains independently uniform.
        return np.trace(rho) / 3
    assert sites == [receive]
    return ray @ rho @ ray


def test_first_signed_matches():
    # The three computational rays agree by colour permutation. All other
    # nine unbiased rays agree by diagonal phase symmetry of the GH lottery.
    rays = (np.array([1, 0, 0]), np.ones(3) / np.sqrt(3))
    for edge, stop in FIRST.items():
        for k in (1, 2, 3):
            t, q = tri.first(k, edge)
            assert t == stop and q > 0
            for n, target in ((t - 1, 0), (t, float(q))):
                own, other = (contrast(k, edge, n, ray) for ray in rays)
                assert abs(1.5 * (own + 3 * other) / 4 - target) < 1e-13


def test_balanced_cycle():
    from fractions import Fraction as F
    import json

    data = tri.report()
    assert json.loads(tri.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    live, reverse, one, all_controls = data["trials"]
    assert live["high_over_low"] == F(601887, 1552055)
    assert live["high_over_low"] * (F(106, 94) ** 6) < F(4, 5)
    assert reverse["high_over_low"] > 3 and one["high_over_low"] > 1
    assert all_controls["high_over_low"] == 1
    for k, row in enumerate(live["readings"], 1):
        q = row["contrast"]
        vals = {
            s: v * (k + ord(s[0])) * (2 * k + ord(s[1])) * (k + sum(map(ord, s)))
            for s, v in q.items()
        }
        assert tri.cycle(vals) == tri.cycle(q) == tri.from_source(F(k, 6))
