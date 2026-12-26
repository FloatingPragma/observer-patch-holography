"""Native Janus contacts, indexed commitments and delivery to quiescence."""

from functools import cache
from math import exp, log, pi, sqrt
from cmath import exp as turn
import hashlib
from random import Random
from ..fold import frames
from ..hinge import native_patch as native
from ..hinge.seam_refinement import segment

ports = frames.ports
opp = frames.opposite


def pole(p, sign):
    return p if sign > 0 else opp[p]


def side(p, u):
    return 1 if p == u or u in frames.R[p] else -1


@cache
def levels():
    return native.atlas()


@cache
def link(level, a, b):
    return native.frames(levels()[level], a, b)


def transmit(level, a, b, word):
    f, g = link(level, a, b)
    port, sign = word
    return native.pulse(f, g, port, sign)


def tape(n, seed):
    # Draw in indexed local streams, before work is scheduled.
    def draw(h):
        r = Random(f"two reports/{seed}/{h}")
        return r.randrange(12), tuple(
            (r.randrange(12), r.randrange(12), r.randrange(12)) for _ in range(3)
        )

    return tuple(draw(h) for h in range(n))


@cache
def hand(version):
    # Store an integer exponent as the exact checkpoint. Here we evaluate
    # the relative phases of the supplied five-level modular hand.
    theta = pi / 6
    rho = (3 + sqrt(5)) / 2
    gaps = (0, 1, 1, rho, rho)
    weights = [exp(-g * log(3)) for g in gaps]
    sigma = [x / sum(weights) for x in weights]
    du = theta / log(3)
    phases = [turn(-1j * version * theta * g) for g in gaps]
    for ph, s in zip(phases, sigma):
        assert abs(ph - (s / sigma[0]) ** (1j * version * du)) < 1e-12
    return dict(
        version=version,
        modular_parameter=version * du,
        phases=[[p.real, p.imag] for p in phases],
    )


def run(
    level,
    opening,
    order=0,
    half=None,
    *,
    service,
    relay,
):
    """Arbitrary ready service followed by completion of ball journals.

    A visitor services a request without reading its own current direction.
    Each returned receipt goes to its own numbered slot. A home can seal
    independently once all six directed transactions touching it are done.
    Each answer uses its own preceding signed receipt. Passive copies
    never feed back into the other author’s pending answers.
    """
    s = levels()[level][0]
    n = s.n_homes
    near = s.across.tolist()
    assert len(opening) == n
    pages = {}
    own = [[] for _ in range(n)]
    inbound = [{} for _ in range(n)]
    seals = {}
    versions = [[] for _ in range(n)]
    balls = [[] for _ in range(n)]
    done = set()
    rng = Random(509)
    scheduler = []

    def physical(h, j, k):
        if half is None:
            return level, h, j
        assert level == 0
        i, _, b, _ = segment([x[0] for x in levels()], h, j, [half(h, k)])
        return 1, i, b

    def ready(h):
        if h in done:
            return False
        if len(own[h]) < 3:
            return True
        if h not in seals:
            return len(inbound[h]) == 3
        k = len(balls[h]) - 1
        return all(j in done or len(balls[j]) > k for j in near[h])

    while len(done) < n:
        available = [h for h in range(n) if ready(h)]
        assert available
        h = (
            available[0]
            if order == 0
            else available[-1]
            if order == 1
            else rng.choice(available)
        )
        scheduler.append(h)
        # The exact hand state is the exponent n of the supplied free turn.
        # A stop check with no new facts creates no clock tick.
        previous = len(own[h]) + len(balls[h])
        k = len(own[h])
        if k < 3:
            j = near[h][k]
            p0, offers = opening[h]
            p = p0 if not k else pole(own[h][-1].q, own[h][-1].w)
            row = service(*physical(h, j, k), p, *offers[k])
            earlier = tuple(relay(*physical(h, j, k), old) for old in own[h])
            assert (h, j) not in pages and h not in inbound[j]
            pages[h, j] = row
            own[h].append(row)
            inbound[j][h] = earlier + (row,)
        elif h not in seals:
            incoming = tuple(inbound[h][j] for j in near[h])
            seals[h] = (tuple(own[h]), incoming)
            balls[h].append({h: seals[h]})
        else:
            # Write a fresh snapshot. Earlier snapshots never change.
            r = len(balls[h]) - 1
            new = balls[h][-1].copy()
            for j in near[h]:
                for origin, record in balls[j][min(r, len(balls[j]) - 1)].items():
                    if origin in new:
                        assert new[origin] == record
                    new[origin] = record
            if len(new) == len(balls[h][-1]):
                assert len(new) == n
                done.add(h)
            else:
                balls[h].append(new)
        current = len(own[h]) + len(balls[h])
        if previous != current:
            assert current == len(versions[h]) + 1
            versions[h].append(hand(current)["version"])
    assert len(pages) == 3 * n
    for (h, j), page in pages.items():
        k = near[h].index(j)
        received = seals[j][1][near[j].index(h)]
        assert seals[h][0][k] == received[-1] == page
        assert received == seals[h][0][: k + 1]
    return pages, balls, scheduler, versions


def digest(pages, balls):
    # A ball stores references to full immutable seals. Include their
    # contents once, and include origin membership for each version.
    events = (
        tuple(sorted(pages.items())),
        tuple(log[0][i] for i, log in enumerate(balls)),
    )
    shell = tuple(tuple(tuple(sorted(b)) for b in log) for log in balls)
    return hashlib.sha256(repr((events, shell)).encode()).hexdigest()
