"""A stationary contrast with zero first response to 18 local gain changes."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import acos, sin
from pathlib import Path

from sympy import Matrix, eye, ones, zeros

from ....row_02.enclosure.transport.transfer.reciprocal import lead

HERE = Path(__file__).resolve().parent
RING = (996, 1016, 968, 644, 688, 691, 689, 666, 667, 665, 998, 999)
SWITCHES = (
    (666, 667, 688, 691, F(27, 80)),
    (667, 688, 999, 1016, F(9, 40)),
    (667, 1016, 688, 999, -F(9, 80)),
)
LIVE = {4: F(4, 15), 7: F(29, 140)}
UNIT = F(1, 20)


def fixture(collider=None):
    src = lead.src
    data = json.loads(src.reference.OUT.read_bytes())
    native = json.loads(src.OUT.read_bytes())["native"]
    if collider:
        lead.m.check_readings(
            json.loads(json.dumps(lead.run(collider))),
            json.loads(lead.OUT.read_bytes()),
        )
    aperture = lead.Lead(data)
    links, C = src.incidence(aperture.faces)
    links = [(i - lead.BASE, j - lead.BASE) for i, j in links]
    faces = [[i - lead.BASE for i in row] for row in aperture.faces]
    start = {int(i) - lead.BASE: v for i, v in native["initial"].items()}
    start.update({664: 5, 688: 4})
    assert set(start) == {664, *RING}
    D = Matrix([[int(i == a) - int(i == b) for a, b in links] for i in sorted(start)])
    assert D * C == zeros(13, 3) and C.T * C == 7 * eye(3) - ones(3)
    return data, start, links, faces, D, C


def turns(start, links, faces, C):
    words = []
    for k, rim in enumerate(faces):
        for j in range(6):
            ring = rim[j:] + rim[:j]
            if abs(lead.m.t.swap_term(start[ring[0]], start[ring[1]]).flux) == 1:
                break
        path = list(zip(ring, ring[1:] + ring[:1]))
        word = path + path[-2:0:-1]
        for sign in (1, -1):
            stocks = start.copy()
            tags = {i: i for i in start}
            impulse = zeros(15, 1)
            for i, j in word[::sign]:
                term = lead.m.t.swap_term(stocks[i], stocks[j])
                stocks[i], stocks[j] = term.left, term.right
                tags[i], tags[j] = tags[j], tags[i]
                impulse[links.index(tuple(sorted((i, j))))] += term.flux * (
                    1 if i < j else -1
                )
            assert stocks == start and all(i == tags[i] for i in tags)
            if sign == 1:
                direction = int(impulse.dot(C[:, k]) / 6)
            assert abs(direction) == 1 and impulse == sign * direction * C[:, k]
        words.append([list(e) for e in word[::direction]])
    return words


def static(start, links, D):
    from .rim import message

    # A parity switch exchanges which of two separated pairs holds a lower.
    lift = D.T * (D * D.T + ones(13)).inv()
    masses = Counter()
    pairs = Counter()
    means = zeros(15, 1)
    covariance = zeros(15)
    rows = []
    for i, j, k, anchor, w in SWITCHES:
        assert not any(
            tuple(sorted((x, y))) in links for x in (i, j) for y in (k, anchor)
        )

        for shift, orientation in product((0, 4, 8), (1, -1)):
            perm = {v: RING[(shift + orientation * a) % 12] for a, v in enumerate(RING)}
            perm[664] = 664
            assert {tuple(sorted((perm[x], perm[y]))) for x, y in links} == set(links)
            for r, s in product((0, 1), repeat=2):
                weight = w * (-1) ** (r + s) / 12
                a, b, c, d = [perm[x] for x in (i, j, k, anchor)]
                remaining = sorted(set(start) - {a, b, c, d, 968, 998})
                arm = dict(zip(remaining, [1] * 3 + [4] + [0] * 3, strict=True))
                arm.update({a: 1, b: 1, c: 1, d: 1, 968: 4, 998: 1})
                arm[(a, b)[r]] = arm[(c, d)[s]] = 5
                message(arm, links)
                assert sorted(arm.values()) == sorted(start.values())
                q = Matrix([lead.m.t.Q[arm[u]] for u in sorted(start)])
                g = lift * q
                assert D * g == q
                masses[weight > 0] += abs(weight)
                for a, b in links:
                    pairs[a, b, arm[a], arm[b]] += weight
                means += weight * g
                covariance += weight * g * g.T
                rows.append((weight, g))
    assert masses[True] == masses[False] == F(27, 40)
    assert not any(pairs.values()) and not any(means)
    assert covariance.trace() == 0
    return covariance, rows


def seed(k):
    if k == 4:
        return [ones(3, 1)], (0, 2, 4), F(6561, 25088)
    return (
        [eye(3)[:, i] - eye(3)[:, (i + 1) % 3] for i in range(3)],
        (0, 1, 2),
        F(81, 203),
    )


def pulse(C, k):
    modes, ages, p = seed(k)
    rows = []
    covariance = zeros(18)
    work = 0
    for v in modes:
        assert C.T * C * v == k * v
        for wait, prob in zip(ages, (p, 1 - 2 * p, p), strict=True):
            # The two signs give the same second moments.
            weight = LIVE[k] * prob / len(modes)
            assert weight > 0
            e, b = C * v, zeros(3, 1)
            work += weight * e.dot(e) / 36
            for _ in range(wait):
                b -= C.T * e / 3
                e += C * b / 3
            z = e.col_join(b)
            covariance += weight * z * z.T
            rows.append((weight, z))
    move = Matrix.vstack(
        Matrix.hstack(eye(15) - C * C.T / 9, C / 3), Matrix.hstack(-C.T / 3, eye(3))
    )
    assert covariance == move * covariance * move.T
    assert covariance[:15, :15].trace() == covariance[15:, 15:].trace() == 36 * UNIT
    assert 18 * work / (36 - k) == UNIT
    return covariance, work, rows


def clock(k):
    theta = acos(1 - k / 18)
    return theta / sin(theta)


def run(collider=None):
    from .rim import message, circle

    data, start, links, faces, D, C = fixture(collider)
    words = turns(start, links, faces, C)
    static_cov, _ = static(start, links, D)
    waves = {k: pulse(C, k) for k in (4, 7)}
    diff = waves[4][0] - waves[7][0] + Matrix.diag(static_cov, zeros(3))
    assert not any(diff.diagonal())
    assert all(LIVE[k] + F(27, 40) < 1 for k in LIVE)
    # Independently read the electrical second moments.
    gram = C.T * diff[:15, :15] * C
    all_modes = ones(3, 1)
    v4 = all_modes.dot(gram * all_modes) / 12
    v7 = (gram.trace() - 4 * v4) / 7
    v0 = diff[:15, :15].trace() - v4 - v7
    assert (v0, v4, v7) == (0, F(9, 5), -F(9, 5))
    w4, w7 = waves[4][1], waves[7][1]
    quadratic = -(C.T * diff[:15, 15:]).trace() / 108
    assert quadratic == w4 - w7 == F(1, 120)
    energy = float(w4) * clock(4) - float(w7) * clock(7)
    held = float(v0) / 36 + sum(
        float(v) * (36 - k) * clock(k) / 648 for k, v in [(4, v4), (7, v7)]
    )
    assert abs(held - energy) < 1e-14 and 1 / 360 < energy < 1 / 250
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        lead=data["lead"],
        lead_sha256=sha256(lead.OUT.read_bytes()).hexdigest(),
        links=[list(e) for e in links],
        faces=faces,
        positive_turns=words,
        sender=message(start, links),
        rim=circle(),
        switches=[[i, j, k, anchor, str(w)] for i, j, k, anchor, w in SWITCHES],
        arms=[
            dict(
                mode=k,
                duty=str(LIVE[k]),
                ages=list(seed(k)[1]),
                side_probability=str(seed(k)[2]),
                idle=str(1 - LIVE[k] - F(27, 40)),
                work=str(waves[k][1]),
            )
            for k in LIVE
        ],
        gradient_squares=list(map(str, static_cov.diagonal())),
        wave_squares=list(map(str, (waves[4][0] - waves[7][0]).diagonal())),
        curl_gram=[[str(x) for x in y] for y in gram.tolist()],
        electric_traces=list(map(str, (v0, v4, v7))),
        quadratic=str(quadratic),
        clock_difference=round(energy, 12),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the two stationary preparations and 18 cancelled responses.")
    else:
        print(json.dumps(result, indent=2))
