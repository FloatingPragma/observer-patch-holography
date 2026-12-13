"""Test the same release switch on the range and feedback instruments and the full ten."""

from collections import Counter
import numpy as np
from ...dynamics import Sector
from ...openwave.row_04 import local
from ..contact_price.guard import allowed
from ..free_records.box import cli
from ..tie_code.study import prefix, signed
from . import conflict


class SameBlock(Sector):
    """Control only. Keep the original basis, including disconnected words."""

    def __init__(self, edges, labels, flux):
        super().__init__(edges, labels, flux)
        words = np.asarray(self.words)
        ids = np.arange(len(words))
        for (a, b), perm in zip(self.edges, self.swaps, strict=True):
            keep = allowed(
                words[:, self.owners.index(a)], words[:, self.owners.index(b)]
            )
            assert np.array_equal(keep, keep[perm])
            perm[~keep] = ids[~keep]
            assert np.array_equal(perm[perm], ids)


def bridge(rule, flux, neighbour=1):
    s = rule(((0, 16),), {0: 5, 16: neighbour}, (flux,))
    v = s.evolve(1)
    return dict(
        initial_flux=flux,
        at_16_one=float(abs(v[1]) ** 2),
        at_16_two=float(abs(s.evolve(2)[1]) ** 2),
        field_gain_one=s.work(v, (0,))["field"] - s.work(s.launch(), (0,))["field"],
    )


def instruments(rule, chart):
    edges = tuple(tuple(x["edge"]) for x in chart["contacts"])
    ends = []
    for tag in (2, 3, 5):
        s = rule(edges, {0: tag, 16: 1, 12: 1}, (-1, -2))
        ends.append(
            float(
                sum(
                    p
                    for w, p in s.distribution(3).items()
                    if w[s.owners.index(12)] == tag
                )
            )
        )
    return dict(
        at_12_three_tags_235=ends,
        occupied=[bridge(rule, f) for f in (-2, -1)],
        vacancy=[bridge(rule, f, 0) for f in (-1, 0)],
    )


def first_matching(p, mode):
    """Test two intact triples and their colour signs on the whole coherent input."""
    v = {w + (4 + p,): a / np.sqrt(7776) for w, a in signed(p).items()}
    # The common initial electric phases matter only within each colour
    # projection, where they are identical. Retain them as a check.
    v = {w: a * np.exp(-1j * sum(q * q for q in prefix(w)) / 108) for w, a in v.items()}
    z = conflict.visit(conflict.visit(v, 7, mode), 3, mode)
    intact = {
        w: a
        for w, a in z.items()
        if sum(t >= 4 for t in w[:3]) == 1 and sum(t >= 4 for t in w[3:6]) == 1
    }
    passed = conflict.project(conflict.project(intact, 1), 0)
    assert abs(conflict.norm(z) - 1) < 2e-12
    return dict(
        wrong_weak_count=1 - conflict.norm(intact), total_miss=1 - conflict.norm(passed)
    )


def read(mounted=False):
    c = local.check_chart(mounted)
    base = conflict.read(mounted)
    probes = {
        name: instruments(rule, c)
        for name, rule in (("registered", Sector), ("within", SameBlock))
    }
    launches = {}
    for p, name in enumerate(("N", "P")):
        weights = Counter()
        for w, a in signed(p).items():
            i, j = w[2:4]
            if i == 5 and j <= 3:
                assert prefix(w)[3] == -1
                weights[-1] += a * a
            if i <= 3 and j == 5 and prefix(w)[3] == 2:
                weights[-2] += a * a  # reverse orientation
        lower = (
            sum(
                weights[r["initial_flux"]] * r["at_16_one"]
                for r in probes["registered"]["occupied"]
            )
            / 7776
        )
        bound = base["launches"][name]["minimum_loss"] + lower
        obs = {k: first_matching(p, k) for k in ("registered", "within", "held")}
        assert obs["registered"]["total_miss"] + 2e-12 >= bound
        assert abs(obs["within"]["total_miss"] - 2 / 9) < 2e-12
        assert abs(obs["held"]["total_miss"]) < 2e-12
        launches[name] = dict(
            weights_minus_one_two=[weights[-1], weights[-2]],
            minimum_miss_with_feedback=bound,
            observations=obs,
        )
    return dict(
        range_manifest_sha256=c["manifest_sha256"],
        rim_manifest_sha256=base["rim_manifest_sha256"],
        probes=probes,
        launches=launches,
    )


if __name__ == "__main__":
    cli(read, __file__)
