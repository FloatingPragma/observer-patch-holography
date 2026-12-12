"""Predict the six static seam contributions from two one-count pilots."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from sympy import Rational, Matrix, diag, eye, ones, zeros

from .. import read as r

HERE = Path(__file__).resolve().parent
GROUPS = ((0, 2, 3), (1, 4, 5))
FACES = (26, 27, 54, 57, 58, 79)


def fixture(collider=None):
    g = r.chart(collider)
    links, owners, d, c, _ = g
    data = json.loads(r.OUT.read_bytes())
    for key, path in zip(
        ("geometry", "halo"), (r.leak.halo.PARENT, r.leak.halo.HALO), strict=True
    ):
        assert sha256(path.read_bytes()).hexdigest() == data[key]
    areas = [
        len(face)
        for path in (r.leak.halo.PARENT, r.leak.halo.HALO)
        for face in json.loads(path.read_bytes())["faces"]
    ]
    start = {
        i: 5 if i in r.MAIN else 1 if i in dict(r.WORD) else 4 if i in r.UPPERS else 0
        for i in owners
    }
    indices = [links.index(tuple(sorted(e))) for e in r.WORD]
    P = Matrix.hstack(*(r.source.stroke(start, links, (i,))[0] for i in indices))
    assert P.T * P == eye(6)
    B = c.T * P
    assert B.rank() == 5 and B * ones(6, 1) == zeros(c.cols, 1)
    assert tuple(i for i in range(c.cols) if any(B[i, :])) == FACES
    for group in GROUPS:
        writes = tuple(indices[j] for j in group)
        jump, after, _ = r.source.stroke(start, links, writes)
        assert jump == sum((P[:, j] for j in group), zeros(len(links), 1))
        assert d * jump == Matrix(
            [r.source.Q[after[i]] - r.source.Q[start[i]] for i in owners]
        )
    return data, g, P, B[list(FACES), :], diag(*(areas[i] for i in FACES))


def predict(B, A, gains):
    """Input gains are used only in the forward step. Recover by two different meters."""
    results = []
    electric, magnetic = zeros(6, 1), zeros(6, 1)
    for group in GROUPS:
        signal = Matrix([int(i in group) for i in range(6)])
        flux = -B * diag(*gains) * signal / 3
        voltage = signal + B.T * A.inv() * flux / 3
        assert all(sum(abs(B[i, j]) for j in group) == 1 for i in range(6))
        for j in group:
            ends = [i for i in range(6) if B[i, j]]
            assert len(ends) == 2
            weight = sum(1 / A[i, i] for i in ends)
            electric[j] = 9 * (1 - voltage[j]) / weight
            magnetic[j] = -3 * B[ends[0], j] * flux[ends[0]]
            assert magnetic[j] == -3 * B[ends[1], j] * flux[ends[1]]
        results.append(
            dict(
                writes=list(group),
                voltage=list(map(str, voltage)),
                flux=list(map(str, flux)),
            )
        )
    assert electric == magnetic == Matrix(gains)
    return results, electric


def run(collider=None):
    data, geometry, P, B, A = fixture(collider)
    _, o, d, c, _ = geometry
    trials, gains = predict(B, A, [1] * 6)
    predicted = sum(gains) / 36
    held = r.verify(geometry, r.MAIN, r.WORD)
    assert str(predicted) == held["work"] == "1/6"
    # A common rescaling is invisible to the complete static write.
    assert not any(B * (2 * gains)) and predict(B, A, [2] * 6)[1] == 2 * gains
    # Check each separate gain and a compensated change.
    for h in [*eye(6).columnspace(), Matrix([1, -1, 1, -1, 1, -1])]:
        plus = predict(B, A, gains + h / 10)[1]
        minus = predict(B, A, gains - h / 10)[1]
        assert 5 * sum(plus - minus) / 36 == sum(h) / 36
    # A symmetric gain on a whole donor star changes the work but no pilot.
    u = d[o.index(919), :].T
    low = d.T * Matrix([-int(i in r.MAIN) for i in o])
    delta = P * ones(6, 1)
    assert not any(c.T * u) and not any(P.T * low)
    assert u.dot(low) == 1 and u.dot(low + delta) == 0
    hidden = ((u.dot(low + delta)) ** 2 - u.dot(low) ** 2) / 36
    assert hidden == -Rational(1, 36)
    # A complete cut seeing both arms can retain the bit on one receiving site.
    small = set(r.MAIN) | set(sum(r.WORD, ()))
    large = small | {
        i for pair in geometry[0] if small.intersection(pair) for i in pair
    }
    assert 917 in small and small < large
    assert (d * low)[o.index(917)] == 0 and (d * (low + delta))[o.index(917)] == 1
    keys = ("release", "run", "manifest_sha256", "lead", "blocks", "geometry", "halo")
    return dict(
        **{k: data[k] for k in keys},
        ordered_swaps=r.WORD,
        faces=FACES,
        areas=list(map(int, A.diagonal())),
        pilots=trials,
        gains=list(map(str, gains)),
        predicted=str(predicted),
        held=held["work"],
        hidden_derivative=str(hidden),
        bit_receivers=[sorted(small), sorted(large)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--collider", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    blob = json.dumps(run(args.collider), indent=2)
    if args.verify:
        assert json.loads(blob) == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified two pilots, six prices, the complete transfer and the blind direction."
        )
    else:
        print(blob)
