"""Exact exterior observability at the restored 61-face aperture."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sympy as s

from .. import read as parent
from . import halo

OUT = halo.HERE / "readings.json"


def data(collider=None):
    base = json.loads(halo.PARENT.read_bytes())
    ring = json.loads(halo.HALO.read_bytes())
    if collider:
        assert halo.r.archive(collider) == base
        assert halo.archive(base, collider) == ring
    inner, d, c, a, _ = parent.esc.topology(base)
    assert len(inner) == 284 and d.rows == 224 and c.rank() == 61
    # A connected graph on 224 owners has exactly 61 independent currents.
    visited = {664}
    for _ in range(d.rows):
        for i, j in inner:
            if i in visited or j in visited:
                visited.update((i, j))
        if len(visited) == d.rows:
            break
    assert len(visited) == d.rows
    chart = {k: base[k] + ring[k] for k in ("faces", "missing")}
    links, _, full, area, _ = parent.esc.topology(chart)
    inside = [links.index(z) for z in inner]
    outside = [k for k in range(len(links)) if k not in inside]
    assert full[inside, :61] == c and not any(full[outside, :61])
    assert all(sum(abs(x) for x in full[k, :]) in (0, 2) for k in inside)
    # Classify every static electric solution. The owner stars with zero
    # curl on all adjacent faces are independent by connectivity.
    curl = full[inside, :]
    owners = sorted(set(sum(inner, ())))
    stars = [
        x for x, row in zip(owners, (d * curl).tolist(), strict=True) if not any(row)
    ]
    assert 664 in stars and len(stars) == len(inner) - curl.rank() == 185
    K = a.inv() * c.T * c
    M = area[61:, 61:].inv() * full[inside, 61:].T * c
    raw = full[outside, 61:] * M
    picks = raw.T.rref()[1]
    taps = [links[outside[k]] for k in picks]
    sensor = -raw[picks, :] / 9
    assert len(taps) == M.rank() == 27
    return inner, d, c, a, K, M, sensor, taps


def norm(m):
    return max(sum(abs(x) for x in row) for row in m.tolist())


def observe(K, M, sensor):
    # Provisional evolution inside. Valid until the first outward reading.
    U = s.eye(61).row_join(s.zeros(61))
    V = s.zeros(61).row_join(s.eye(61))
    rows = []
    for _ in range(8):
        rows.append(sensor * U)
        V = V - K * U / 3
        U = U + V / 3
    matrix = s.Matrix.vstack(*rows)
    basis = matrix.T.rref()[1]
    counts = [sum(k < 27 * i for k in basis) for i in range(1, 9)]
    assert counts == [27, 54, 74, 94, 104, 114, 118, 122]
    _, pivots = sensor.rref()
    recover = M[:, pivots] * sensor[:, pivots].inv()
    assert recover * sensor == M
    selected = matrix[basis, :]
    augmented = selected.row_join(s.eye(selected.rows)).to_DM().to_field()
    reduced, pivots = augmented.rref(method="GJ")
    inverse = reduced.to_Matrix()[:, selected.cols :]
    assert inverse * selected == s.eye(122)
    return matrix, counts, basis, norm(inverse), norm(recover)


def unit(start, links, col):
    # Stage one colour and a vacancy at an edge. Subtract every approach stroke.
    remaining = {k: links[k][:: int(v)] for k, v in enumerate(col) if v}
    word = ()
    while remaining:
        first = min(remaining)
        cycle = s.zeros(len(links), 1)
        x, _ = remaining[first]
        z = x
        while True:
            k = next(k for k, e in remaining.items() if e[0] == z)
            z = remaining.pop(k)[1]
            cycle[k] = col[k]
            if z == x:
                break
        stage = ()
        for at, want in zip(links[first], (1, 0), strict=True):
            stocks = parent.stroke(start, links, stage)[1]
            source = next(i for i, v in stocks.items() if v == want)
            path = parent.path(at, source, links, range(len(links)))
            stage += path + path[-2::-1]
        stocks = parent.stroke(start, links, stage)[1]
        turn, e = parent.turn(stocks, links, cycle, [first])
        if e[first] != cycle[first]:
            turn = turn[::-1]
        word += stage + turn + stage[::-1]
    e, q, tags = parent.stroke(start, links, word)
    assert e == col and q == start and all(i == v for i, v in tags.items())
    return word


def control(links, c, a, K, M, matrix):
    q = parent.r.fixture()[1]
    start = {i: q.get(i, 0) for i in sorted(set(sum(links, ())))}
    delta = s.eye(61)[:, 0] - s.eye(61)[:, 1]
    u = -3 * delta + 4 * K * delta / 9 - K * K * delta / 81
    tau = -2 * delta + 5 * K * delta / 27 - K * K * delta / 243
    b = 3 * delta + K * tau
    assert sum(a * b) == 0
    shots = []
    bridge = (links.index((664, 996)),)
    w = parent.stroke(start, links, bridge)[0]
    assert c.T * w == (c.T * w)[0] * delta
    shots.append((-9 / (c.T * w)[0], bridge, ()))
    for i in range(61):
        if tau[i] or b[i] or u[i]:
            loop = unit(start, links, c[:, i])
            if tau[i]:
                shots.append((-3 * tau[i], loop, ()))
            if u[i] != b[i] / 3:
                shots.append((u[i] - b[i] / 3, (), loop))
    shots.append((-sum(w for w, _, _ in shots), (), ()))
    mass = sum(w for w, _, _ in shots if w > 0)
    E = s.zeros(c.rows, 1)
    B = s.zeros(c.cols, 1)
    for weight, early, late in shots:
        first, stocks, tags = parent.stroke(start, links, early)
        second, after, rev = parent.stroke(stocks, links, early[::-1] + late)
        assert after == start and all(tags[rev[j]] == j for j in start)
        # The early stroke touches no edge of the boundary.
        assert all(sum(abs(y) for y in c[k, :]) == 2 for k, x in enumerate(first) if x)
        field = -a.inv() * c.T * first / 3
        B += weight * field
        E += weight * (first + c * field / 3 + second)
    assert B == b and E == c * u
    expected = matrix * u.col_join(b) / mass
    assert not any(expected[:189]) and any(expected[189:])
    for j in range(8):
        assert bool(any(M * u)) == (j == 7)
        b -= K * u / 3
        u += b / 3
        if j == 2:
            assert not any(u) and b == 3 * delta
    return dict(
        mass=str(mass),
        shots=len(shots),
        max_exchanges=max(2 * len(a) + len(b) for _, a, b in shots),
        eighth_outputs=list(map(str, expected[189:])),
    )


def run(collider=None):
    inner, d, c, a, K, M, sensor, taps = data(collider)
    matrix, counts, basis, condition, recover = observe(K, M, sensor)
    # Static negative lower at 664 screened by three unit colours.
    owners = sorted(set(sum(inner, ())))
    q = -s.eye(d.rows)[:, owners.index(664)]
    static = d.T * q
    assert (d * static).T.tolist()[0].count(1) == 3 and (d * static)[
        owners.index(664)
    ] == -3
    assert static.dot(static) == 3 and not any(c.T * static)
    assert all(sum(abs(y) for y in c[k, :]) == 2 for k, x in enumerate(static) if x)
    halo_area = sum(map(len, json.loads(halo.HALO.read_bytes())["faces"]))
    assert halo_area < 81
    # Pure returned turn. Before the fourth count every exterior displacement vanishes.
    assert [len(matrix[: 27 * i, :61].rref()[1]) for i in range(1, 5)] == [
        27,
        47,
        57,
        61,
    ]
    pure = matrix[:, 0]
    assert not any(pure[:81]) and any(pure[81:108])
    # Uniform absolute error e on all 216 appointments. Conservative bound
    # for unknown exterior recirculation in the area-weighted norm.
    err = 0
    for _ in range(7):
        err = 3 * err + 5 * recover * (1 + 3 * err)
    fixed = s.zeros(1, 61).row_join(s.ones(1, 61) * a)
    rows = fixed.col_join(matrix[basis, :]).T.to_DM().to_field().rref(method="GJ")[1]
    omit = [i for i in range(len(basis)) if i + 1 not in rows]
    assert len(omit) == 1
    saved = json.loads(parent.OUT.read_bytes())
    return dict(
        **{
            k: saved[k]
            for k in (
                "run",
                "release",
                "blocks",
                "index_sha256",
                "manifest_sha256",
                "lead",
            )
        },
        geometry=sha256(halo.PARENT.read_bytes()).hexdigest(),
        halo=sha256(halo.HALO.read_bytes()).hexdigest(),
        faces=61,
        owners=d.rows,
        seams=len(inner),
        outside_faces=M.rows,
        taps=[list(t) for t in taps],
        ranks=counts,
        appointments=[[i // 27 + 1, i % 27] for i in basis],
        omit_at_fixed_flux=omit[0],
        inverse_norm=str(condition),
        recover_norm=str(recover),
        error_multiplier=str(condition * (1 + 3 * err)),
        fourth_pure_turn=list(map(str, pure[81:108])),
        control=control(inner, c, a, K, M, matrix),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--collider", type=Path)
    args = p.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads(OUT.read_bytes())
        print("Verified the exterior detector and seven-quiet-count control.")
    else:
        print(json.dumps(result, indent=2))
