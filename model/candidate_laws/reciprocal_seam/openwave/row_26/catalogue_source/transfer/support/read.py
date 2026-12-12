"""A two-count comparison on the restored aperture, prepared by integer strokes."""

import argparse
from collections import Counter, deque
from itertools import product
from hashlib import sha256
from pathlib import Path
import json
import sympy as s
from .. import read as r
from .....row_02.enclosure.transport.transfer.escape import measure as esc

OUT = Path(__file__).with_name("readings.json")
Q = r.lead.m.t.Q
R = s.Rational


def target(x, c, h, inside):
    # Work in flux units phi = area * b. Columns 0..10 are all active faces.
    z = s.zeros(c.rows, 11)
    for edge in (7, 8):
        z[inside[edge], 7] = -R(3, 140)
        z[inside[edge], 10] = R(3, 140)
    assert not any((c.T * z).diagonal()) and not any(z * s.ones(11, 1))
    y = x * c / 6 + z
    # Prescribe the NEXT flux cross moments to balance the next electric squares.
    demand = ((x * c - 6 * z) * h * c.T).diagonal()
    nxt = s.zeros(11)
    available = list(product(range(11), repeat=2))
    available = [(i, j) for i, j in available if i < j]
    for k in range(c.rows):
        faces = [j for j, w in enumerate(c[k, :]) if w]
        if len(faces) < 2:
            assert not demand[k]
            continue
        i, j = faces
        v = -demand[k] / (2 * h[i, i] * h[j, j])
        if (i, j) in available:
            nxt[i, j] = nxt[j, i] = v
            available.remove((i, j))
        assert nxt[i, j] == v
    # Complete flux conservation using pairs that share no seam.
    m = s.Matrix([[int(i in pair) for pair in available] for i in range(11)])
    basis = range(m.cols)
    w = m.T * (m * m.T).inv() * (-nxt * s.ones(11, 1))
    for k, v in zip(basis, w, strict=True):
        i, j = available[k]
        nxt[i, j] = nxt[j, i] = v
    sig = nxt + (c.T * z + z.T * c) / 3
    assert not any(sig * s.ones(11, 1))
    return x.row_join(y).col_join(y.T.row_join(sig))


def move(v, c, h):
    a = s.eye(c.rows).row_join(c * h / 3)
    a = a.col_join(s.zeros(c.cols, c.rows).row_join(s.eye(c.cols)))
    b = s.eye(c.rows).row_join(s.zeros(c.rows, c.cols))
    b = b.col_join((-c.T / 3).row_join(s.eye(c.cols)))
    u = a * b
    return u * v * u.T


def stroke(start, links, word):
    stocks = start.copy()
    e = s.zeros(len(links), 1)
    tags = {i: i for i in stocks}
    for k in word:
        i, j = links[k]
        term = r.lead.m.t.swap_term(stocks[i], stocks[j])
        e[k] += term.flux
        stocks[i], stocks[j] = term.left, term.right
        tags[i], tags[j] = tags[j], tags[i]
    return e, stocks, tags


def turn(start, links, col, inside):
    # Follow the oriented Euler circuit from a nonzero charge difference.
    dirs = {k: links[k][:: int(v)] for k, v in enumerate(col) if v}
    first = next(
        k
        for k in inside
        if k in dirs and Q[start[links[k][0]]] != Q[start[links[k][1]]]
    )
    word = [first]
    u = dirs.pop(first)[1]
    while dirs:
        k = next(k for k in dirs if dirs[k][0] == u)
        word.append(k)
        u = dirs.pop(k)[1]
    word = tuple(word + word[-2:0:-1])
    e, stocks, tags = stroke(start, links, word)
    assert start == stocks and all(k == v for k, v in tags.items())
    assert e == e[first] * col[first] * col and e[first]
    return word, e


def moments(p):
    return list(p) + [p[i] * p[j] for i in range(len(p)) for j in range(i + 1)]


def earlybasis(start, links, c, inside):
    # Select independent flux moments by short words. Verify rank exactly later.
    pivots = {}
    out = []
    for n in (1, 2, 3):
        for word in product(inside, repeat=n):
            e, q, tags = stroke(start, links, word)
            if not e[word[-1]]:
                continue
            p = -c.T * e
            a = [int(z) % 1009 for z in moments(p[:10])]
            for i in range(len(a)):
                if not a[i]:
                    continue
                if i not in pivots:
                    t = pow(a[i], -1, 1009)
                    pivots[i] = [z * t % 1009 for z in a]
                    back, stocks, rev = stroke(q, links, word[::-1])
                    assert (
                        stocks == start
                        and back == -e
                        and all(tags[rev[j]] == j for j in start)
                    )
                    out.append((word, p / 3))
                    break
                t = a[i]
                a = [(x - t * y) % 1009 for x, y in zip(a, pivots[i], strict=True)]
            if len(out) == 65:
                return out
    raise AssertionError


def path(a, b, links, inside):
    todo = deque([(a, ())])
    seen = {a}
    while todo:
        i, w = todo.popleft()
        if i == b:
            return w
        for k in inside:
            if i in links[k]:
                j = sum(links[k]) - i
                if j not in seen:
                    seen.add(j)
                    todo.append((j, w + (k,)))
    raise AssertionError


def switches(start, links, inside):
    for i, j, k, anchor, w in r.SWITCHES:
        for shift, orientation in product((0, 4, 8), (1, -1)):
            perm = {
                v: r.RING[(shift + orientation * a) % 12] for a, v in enumerate(r.RING)
            }
            for u, v in product((0, 1), repeat=2):
                a, b, c, d = [perm[x] for x in (i, j, k, anchor)]
                remaining = sorted(set(perm) | {664})
                remaining = sorted(set(remaining) - {a, b, c, d, 968, 998})
                arm = dict(zip(remaining, [1] * 3 + [4] + [0] * 3, strict=True))
                arm.update({a: 1, b: 1, c: 1, d: 1, 968: 4, 998: 1})
                arm[(a, b)[u]] = arm[(c, d)[v]] = 5
                q = start.copy()
                word = ()
                for x in sorted(arm):
                    if q[x] != arm[x]:
                        y = next(y for y in sorted(arm) if q[y] == arm[x] and y > x)
                        p = path(x, y, links, inside)
                        word += p + p[-2::-1]
                        q[x], q[y] = q[y], q[x]
                assert stroke(start, links, word)[1] == q
                yield word, s.sympify(w) * (-1) ** (u + v) / 12


def solve(start, links, inside, c, h, v):
    # All coordinates refer to the RELEASE displacement relative to an idle shot.
    tours = [turn(start, links, col, inside) for col in c.columnspace()]
    assert len(tours) == 11
    late = [((k,), stroke(start, links, (k,))[0]) for k in inside]
    picks = s.Matrix.hstack(*(e for _, e in tours + late)).rref()[1]
    assert len(picks) == 23
    late = [late[i - 11] for i in picks[11:]]
    early = earlybasis(start, links, c, inside)
    f = s.Matrix([moments(p[:10]) for _, p in early]).T
    chosen = f[:10, :].rref()[1]
    columns = [e.col_join(s.zeros(11, 1)) for _, e in tours + late]
    for i in chosen:
        p = early[i][1]
        columns.append((c * h * p / 3).col_join(p))
    basis = s.Matrix.hstack(*columns)
    piv = basis.T.rref()[1]
    left = basis[piv, :].inv() * s.eye(v.rows)[piv, :]
    # First realize all purely magnetic moments. All early words are reversed
    # after one field step and before any late writes.
    mean = s.zeros(v.rows, 1)
    table = Counter()
    sig = v[-11:, -11:]
    weights = f.inv() * s.Matrix(
        [0] * 10 + [sig[i, j] for i in range(10) for j in range(i + 1)]
    )
    for (word, p), w in zip(early, weights, strict=True):
        if w:
            table[word, ()] += w
            a = (c * h * p / 3).col_join(p)
            mean -= w * a
            v -= w * a * a.T
    for word, w in switches(start, links, inside):
        table[(), word] += w
        a = stroke(start, links, word)[0].col_join(s.zeros(11, 1))
        mean -= w * a
        v -= w * a * a.T
    mean = left * mean
    delta = left * v * left.T
    assert basis * delta * basis.T == v and not any(mean[11:])
    assert not any(delta[11:23, 11:23]) and not any(delta[23:, 23:])
    # Nonzero products use at most one early excursion and one late open word.
    words = [((), w) for w, _ in tours + late] + [(early[k][0], ()) for k in chosen]
    for i, (a, b) in enumerate(words):
        if mean[i]:
            table[a, b] += mean[i] / 2
            table[a, b[::-1]] -= mean[i] / 2
        for j in range(i + 1):
            w = delta[i, j] / (1 + (i == j))
            if w:
                x, y = words[j]
                assert not (x and a)
                table[a + x, y + b] += w
                table[a, b] -= w
                table[x, y] -= w
    table[(), ()] -= sum(table.values())
    return {k: w for k, w in table.items() if w}


def make(collider=None):
    data, q, inner, _, D, C = r.fixture(collider)
    saved = json.loads(esc.OUT.read_bytes())
    assert all(data[key] == saved[key] for key in ("run", "release", "manifest_sha256"))
    if collider:
        assert esc.archive(collider) == saved["geometry"]
    links, d, c, a, _ = esc.topology(saved["geometry"])
    inside = [links.index(k) for k in inner]
    c = c[:, :11]
    h = a.inv()[:11, :11]
    start = {i: q.get(i, 0) for i in sorted(set(sum(links, ())))}
    x = r.static(q, inner, D)[0] + (r.pulse(C, 4)[0] - r.pulse(C, 7)[0])[:15, :15]
    j = s.eye(len(links))[:, inside]
    assert j.T * c[:, :3] == C
    v = target(j * x * j.T, c, h, inside)
    core = inside + list(range(c.rows, c.rows + 3))
    original = (
        r.pulse(C, 4)[0]
        - r.pulse(C, 7)[0]
        + s.diag(r.static(q, inner, D)[0], s.zeros(3))
    )
    assert v[core, core] == original
    post = move(v, c, h)
    assert not any(v.diagonal()) and not any(post.diagonal())
    table = solve(start, links, inside, c, h, v)
    return saved, links, start, c, h, v, table


def price(c, h, v, geometry, links):
    import math

    # Exact matrix moments with a Chebyshev tail for every unobserved completion.
    edges, _, full, a, _ = esc.topology(geometry)
    assert full[[edges.index(z) for z in links], :11] == c
    assert a[:11, :11].inv() == h
    for col, end in enumerate(geometry["ends"][:2]):
        for i, row in enumerate(full[:, :end].tolist()):
            if any(row):
                assert sum(abs(t) for t in full[i, : geometry["ends"][col + 1]]) == 2
    x = v[:-11, :-11]
    y = v[:-11, -11:]
    mixed = h * (c.T * y + y.T * c) / 6
    D = h * v[-11:, -11:] - mixed
    B = h * c.T * x * c
    K = a.inv() * full.T * full
    n = 5
    T = [s.eye(K.rows), 2 * K / 9 - s.eye(K.rows)]
    for _ in range(2, n + 1):
        T.append(2 * T[1] * T[-1] - T[-2])

    def project(f):
        coeff = [(f * t[:11, :11]).trace() for t in T]
        bound = math.isqrt(int(11 * (f * f).trace())) + 1

        def power(k):
            if k < 0:
                return (0, 0)
            terms = [math.comb(2 * k, k + i) * (1 + (i != 0)) for i in range(n + 1)]
            return (
                sum(z * w for z, w in zip(terms, coeff, strict=True)) * R(9, 4) ** k,
                bound * (4**k - sum(terms)) * R(9, 4) ** k,
            )

        return power

    d, b, m = map(project, (D, B, mixed))
    val = err = pressure = perr = s.S.Zero
    for k in range(26):
        scale = R(1, 36 * 9**k * (2 * k + 1) * math.comb(2 * k, k))
        u, du = d(k)
        z, dz = b(k - 1)
        y, dy = m(k)
        val += scale * (u + z)
        err += scale * (du + dz)
        pressure += scale * ((1 + 2 * k) * (u + z) - y)
        perr += scale * ((1 + 2 * k) * (du + dz) + dy)
    assert all(11 * (f * f).trace() < 100**2 for f in (D, B, mixed))
    # All three omitted series, including the multiplier 1+2k, fit here.
    tail = R(100 * 3 * 54 * 2, 36 * 4**26)
    return [
        (val - err - tail, val + err + tail),
        (pressure - perr - tail, pressure + perr + tail),
    ]


def replay(links, start, c, h, v, table):
    # Read the raw release records back from the signed words independently.
    decoder = h.inv() * (c.T * c).inv() * c.T
    stock_pairs = Counter()
    mean = Counter()
    products = Counter()
    ledger = 0
    mass = sum(w for w in table.values() if w > 0)
    assert mass > 0 and sum(table.values()) == 0
    for (early, late), w in table.items():
        a, q, _ = stroke(start, links, early)
        assert all(sum(abs(y) for y in c[j, :]) == 2 for j, x in enumerate(a) if x)
        p = -c.T * a / 3
        e = a + c * h * p / 3
        b, q, _ = stroke(q, links, early[::-1] + late)
        ledger += w * (a.dot(a) + 2 * e.dot(b) + b.dot(b) - p.dot(h * c.T * b) / 3) / 36
        released = e + b
        after = released + c * h * (p - c.T * released / 3) / 3
        # Conditional electric means on separate terminal copies suffice.
        seen = 3 * decoder * (after - released) + c.T * released / 3
        assert seen == p
        z = released.col_join(seen)
        assert sum(p) == 0
        nz = [(i, x) for i, x in enumerate(z) if x]
        for i, x in nz:
            mean[i] += w * x
            for j, y in nz:
                if i <= j:
                    products[i, j] += w * x * y
        for i, j in links:
            stock_pairs[i, j, q[i], q[j]] += w
    assert not any(mean.values()) and not any(stock_pairs.values())
    assert all(
        products[i, j] == v[i, j] for i in range(v.rows) for j in range(i, v.rows)
    )
    assert ledger == -(h * c.T * v[:-11, -11:]).trace() / 108 == R(1, 252)
    return mass


def run(collider=None):
    from . import rings

    saved, links, start, c, h, v, table = make(collider)
    mass = replay(links, start, c, h, v, table)
    file = OUT.with_name("rings.json")
    geometry = json.loads(file.read_bytes())
    assert geometry["faces"][:12] == saved["geometry"]["faces"]
    if collider:
        assert rings.archive(collider) == geometry
    energy, rate = price(c, h, v, geometry, links)
    assert R(1, 640) < energy[0] < energy[1] < R(1, 625)
    assert R(1, 6000) < rate[0] < rate[1] < R(1, 5700)
    assert 9 * rate[1] < energy[0]
    # One more free count at the original three faces is fully determined.
    post = move(v, c, h)
    later = move(post, c, h)
    drift = list(later.diagonal()[-11:-8])
    spoke = links.index((664, 667))
    observed = later[spoke, spoke]
    assert observed
    assert any(drift)

    def report(bounds):
        return [float(x / mass) for x in bounds]

    return dict(
        **{
            k: saved[k]
            for k in ("run", "release", "manifest_sha256", "lead", "index_sha256")
        },
        blocks=[1485, 1486],
        rings_sha256=sha256(file.read_bytes()).hexdigest(),
        escape_sha256=sha256(esc.OUT.read_bytes()).hexdigest(),
        face_counts=geometry["ends"],
        tickets=len(table),
        ticket_sha256=sha256(
            json.dumps([[a, b, str(w)] for (a, b), w in sorted(table.items())]).encode()
        ).hexdigest(),
        largest_swap_count=max(2 * len(a) + len(b) for a, b in table),
        mass=str(mass),
        quadratic=str(1 / (252 * mass)),
        additive=report(energy),
        common_gain_derivative=report(rate),
        matched_squares_per_count=len(links) + 11,
        matched_counts=[0, 1],
        second_step_664_667=str(observed / mass),
        second_step_flux_squares=[str(x / mass) for x in drift],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--collider", type=Path)
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    result = run(a.collider)
    if a.verify:
        assert result == json.loads(OUT.read_bytes())
        print("Verified integer release, all-contact readback and the angular price.")
    else:
        print(json.dumps(result, indent=2))
