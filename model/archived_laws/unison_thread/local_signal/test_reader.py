"""Independent checks of the ordinary receiver test, using delivered measurements."""

from functools import cache
from hashlib import sha256
import json
import math
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.special import expit

from ...chime import memory, ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import Spindle
from ...unison_weave import law as weave
from ...unison_weave.transport import face
from . import packet, read, settle


@pytest.fixture(scope="module")
def rows():
    return list(packet.load())


@pytest.fixture(scope="module")
def published():
    return json.loads((settle.HERE / "report.json").read_bytes())


def compare(actual, expected):
    if isinstance(expected, dict):
        assert set(actual) == set(expected)
        for k, value in expected.items():
            compare(actual[k], value)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=1e-11, abs=2e-10)
    else:
        assert actual == expected


def test_published_report(published):
    source = sha256((settle.ROOT / "manifest.json").read_bytes()).hexdigest()
    assert source == published["source"]
    compare(read.read(), published)
    assert [published[k]["n"] for k in ("L1", "L2")] == [512, 24]
    for name in ("to_zero", "from_zero", "MA", "AD"):
        primary = published["all"][name]
        assert primary["log_e"] > math.log(1000)
        control = "other" if "other" in primary else "previous"
        assert primary[control]["log_e"] < 0


@cache
def chart(level):
    """Recover physical seam IDs and orientation using the native corner walks."""
    faces = sphere.sphere(level).tolist()
    info = dict(faces=faces, neighbors=sphere.adjacency(faces))
    routes = np.array([face(info, v) for v in range(12)])
    a, b = routes.transpose(2, 0, 1)
    sides = memory.chart(info)[0]
    index = {tuple(edge): k for k, edge in enumerate(sides)}
    ids = np.array(
        [
            [index[tuple(sorted(set(faces[u]) & set(faces[v])))] for u, v in path]
            for path in routes
        ]
    )
    colors = weave.colours(level)
    i, j = sides[ids].transpose(2, 0, 1)
    port = weave.FACE[(colors[i] ^ colors[j]) - 1]
    assert len(set(ids.ravel())) == 60
    for actual, expected in zip(
        settle.rings(level), (a, ids, a > b, port), strict=True
    ):
        np.testing.assert_array_equal(actual, expected)
    return a, a > b, port


@cache
def integral(port, sign):
    """Numerically integrate the full port drive. Zero sign hides both halves."""
    if sign == 0:
        return (integral(port, -1) + integral(port, 1)) / 2
    unit = np.eye(12)[port]

    def integrand(t):
        return (
            math.sqrt(2 / math.pi)
            * math.exp(-t * t / 2)
            * ports.drive(unit * (sign * t))
        )

    value, error = quad_vec(integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12)
    assert error < 1e-11
    return value


def quadrature(local, rev, port, target, sign):
    """The two measured pulses use Spindle. Average the other three separately."""
    lo, hi = local.reshape(-1, 2).T
    address = np.broadcast_to(port[:, [0, 4]], local.shape[:-1])
    pulses = Spindle.turns(SimpleNamespace(port=address.ravel()), lo, hi)
    pulses = pulses.reshape(*address.shape, 5, 5)
    product = pulses[:, :, 0]
    assert not rev[:, 0].any() and rev[:, 4].all()
    for k in (1, 2, 3):
        angle_sign = sign if k == target else 0
        matrices = np.stack([integral(p, angle_sign) for p in port[:, k]])
        matrices[rev[:, k]] = connection.adj(matrices[rev[:, k]])
        product = matrices @ product
    return connection.channels(connection.adj(pulses[:, :, 1]) @ product)


def field_summary(scores, positive):
    assigned = expit(np.where(positive, scores, -scores))
    return dict(
        n=positive.size,
        right=int((assigned > 0.5).sum()),
        log_e=math.fsum(np.log(2 * assigned).ravel()),
    )


@pytest.mark.parametrize("target,label", [(1, "MA"), (2, "AD")])
def test_field(rows, published, target, label):
    totals = []
    for level in (1, 2):
        starts = [r for size, _, r in rows if size == level and len(r["first"])]
        offers = np.stack([x["first"][0] for x in starts])
        rate = np.stack([x["readings"][0] for x in starts])
        local = offers[:, :, [0, 4]]
        _, rev, port = chart(level)
        means = []
        for bit in (-1, 1):
            expected = quadrature(local, rev, port, target, bit)
            actual = read.means(
                np.broadcast_to(port, offers.shape[:-1]), rev, local, target, bit
            )
            np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-12)
            means.append(expected)
        minus, plus = means
        score = (((rate - minus) ** 2).sum(-1) - ((rate - plus) ** 2).sum(-1)) / 6
        positive = offers[:, :, target, 0] > offers[:, :, target, 1]
        totals.append((score, positive))
    totals.append(tuple(map(np.concatenate, zip(*totals, strict=True))))
    for group, (score, positive) in zip(("L1", "L2", "all"), totals, strict=True):
        other = positive[:, list(range(1, 12)) + [0]]
        result = dict(
            **field_summary(score, positive),
            other=field_summary(score, other),
            home0=field_summary(score[:, 0], positive[:, 0]),
        )
        compare(result, published[group][label])


def summarize(products):
    n_right = products.count(1)
    n_wrong = products.count(-1)
    logs = [
        n_right * math.log(1 + weight) + n_wrong * math.log(1 - weight)
        for weight in (0.05, 0.1, 0.2, 0.4, 0.6, 0.8)
    ]
    return dict(
        writes=len(products),
        guesses=n_right + n_wrong,
        right=n_right,
        log_e=math.log(math.fsum(math.exp(v) for v in logs) / len(logs)),
    )


@pytest.mark.parametrize("source,dest,name", [(2, 0, "to_zero"), (0, 2, "from_zero")])
def test_words(rows, published, source, dest, name):
    for group in ("L1", "L2", "all"):
        products, previous = [], []
        odd = direct = 0
        for size, _, r in rows:
            if group not in ("all", f"L{size}"):
                continue
            homes = chart(size)[0][0]
            old = 0
            for partners, words, offers in zip(
                r["lab"], r["word"], r["offers"], strict=True
            ):
                slot = list(partners[dest]).index(homes[1])
                incoming = int(words[dest, slot]) // 9 % 3
                edge = 0 if source == 0 else 1
                m_index = int(homes[1] > homes[source])
                win = offers[edge, m_index] > offers[edge, 1 - m_index]
                sign = 1 if win else -1
                previous.append(old * sign)
                old = incoming - 1
                products.append(old * sign)
                i, j = [list(partners[1]).index(homes[k]) for k in (source, dest)]
                word = int(words[1, i])
                total = word // 27 + word // 9 % 3
                if total % 2:
                    odd += 1
                    if i + 1 == j:
                        direct += 1
                        assert incoming == total // 2 + int(win)
        result = dict(
            **summarize(products),
            previous=summarize(previous),
            odd=odd,
            consecutive=direct,
        )
        compare(result, published[group][name])


def test_missing_or_ambiguous_setting(rows):
    level, _, r = rows[0]
    homes = chart(level)[0][0]
    with pytest.raises(ValueError, match="missing slot"):
        read.incoming(r["lab"][:, 0], r["word"][:, 0], homes[2])
    offers = r["offers"].copy()
    offers[0, 1, 0] = offers[0, 1, 1]
    with pytest.raises(ValueError, match="tie"):
        packet.verify(homes, r["word"], r["lab"], offers)
