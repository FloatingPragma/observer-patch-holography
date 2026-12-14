"""A four-basis colour comparison after free exchange on the two B,C,D paths."""

from itertools import product
import json
from math import sqrt

import numpy as np

from ....dynamics import Sector
from .inputs import load

STOPS = range(13)
COLOURS = range(1, 4)


def rays():
    """Computational basis followed by the three quadratic Fourier bases."""
    j = np.arange(3)
    return np.vstack(
        [np.eye(3)]
        + [
            np.exp((2j * np.pi / 3) * ((a * j**2 + b * j) % 3)) / sqrt(3)
            for a, b in product(range(3), repeat=2)
        ]
    )


def native(trial):
    """All 27 launch columns. Sector words have their own owner sort order."""
    bc, cd = trial["contacts"][-2:]
    b, c = bc["offsets"]
    c0, d = cd["offsets"]
    assert c0 == c and cd["rank"] < bc["rank"]
    assert trial["charges_HABC_D"][-3:] == [1, 1, 1]
    assert all(k["primary"] == [0, 0] and k["decision"] == 0 for k in (bc, cd))
    order = (b, c, d)
    edges = [(c, d), (b, c)]
    matrix = np.zeros((len(STOPS), 27, 27), complex)
    for i, word in enumerate(product(COLOURS, repeat=3)):
        area = Sector(edges, dict(zip(order, word, strict=True)), [0, 0])
        assert area.layers == ((0,), (1,))
        assert area.exterior == (1, 1, 1)
        assert set(area.fluxes) == {(0, 0)}
        rows = [
            sum(
                (w[area.owners.index(h)] - 1) * place
                for h, place in zip(order, (9, 3, 1), strict=True)
            )
            for w in area.words
        ]
        for n in STOPS:
            matrix[n, rows, i] = area.evolve(n)
    return order, matrix


def matter(broken=None):
    """Independent tensor exchange. A missed visit is an idle count."""
    x = np.eye(27, dtype=complex).reshape(3, 3, 3, 27)
    result = []
    for n in STOPS:
        result.append(x.reshape(27, 27))
        first = 1 - n % 2
        if first != broken:
            y = x.swapaxes(first, first + 1)
            x = ((x + y) - 1j * (x - y)) / 2
    return np.asarray(result)


def records(transfer):
    """Each ray at D has nine equally likely and independent sharp B,C starts."""
    frame = rays()
    y = np.einsum("nbcdij,kj->nkbcdi", transfer.reshape(-1, 3, 3, 3, 9, 3), frame)
    # y indices: stop, D input, B output, C output, D output, bystander draw.
    b = np.einsum("nkbcdi,kb->nkcdi", y, frame.conj())
    c = np.einsum("nkbcdi,kc->nkbdi", y, frame.conj())
    f, middle = [np.sum(abs(t) ** 2, axis=(2, 3, 4)) / 9 for t in (b, c)]

    # Same alphabet, D initially sharp in colour 1. Read B and C together.
    def joint(i, j):
        z = np.einsum("nbcdi,b,c->ndi", y[:, 0], frame[i].conj(), frame[j].conj())
        return np.sum(abs(z) ** 2, axis=(1, 2)) / 9

    pair = np.column_stack((joint(3, 6), joint(6, 3)))
    return f, middle[:, 0], pair


def random_swaps():
    """Independent fair full permutation or stay at each appointed contact."""
    location = np.array([0.0, 0.0, 1.0])
    result = []
    for n in STOPS:
        result.append((1 + 2 * location[0]) / 3)
        i = 1 - n % 2
        location[i : i + 2] = location[i : i + 2].mean()
    return result


def rounded(y):
    return np.round(y, 12).tolist()


def experiment(trial, independent):
    order, matrix = native(trial)
    assert np.max(abs(matrix - independent)) < 1e-12
    fidelity, c, joint = records(matrix)
    np.testing.assert_allclose(
        fidelity, np.repeat(fidelity[:, :1], 12, axis=1), atol=1e-13, rtol=0
    )
    odd = np.arange(1, 12, 2)
    forecast = (fidelity[odd, 0] + c[odd]) / 2 + 3 * sqrt(3) * (
        joint[odd, 0] - joint[odd, 1]
    ) / 2
    np.testing.assert_allclose(forecast, fidelity[odd + 1, 0], atol=1e-13, rtol=0)
    return dict(
        BCD=list(order),
        contacts=trial["contacts"][-2:],
        yes_B=rounded(fidelity),
        mean_B=rounded(fidelity.mean(1)),
        sharp_C=rounded(c),
        joint_BC=rounded(joint),
        next_B=rounded(forecast),
    )


def report():
    d = load()
    independent = matter()
    broken = []
    for cut in (0, 1):
        f, _, _ = records(matter(cut))
        assert np.max(abs(f - 1 / 3)) < 1e-13
        broken.append(rounded(f.mean(1)))
    f, _, _ = records(independent)
    return dict(
        **{k: d[k] for k in ("manifest_sha256", "release", "seed", "run", "shot")},
        regions_sha256=d["digests"]["regions"],
        counts=list(STOPS),
        readings=[experiment(t, independent) for t in d["colour"]],
        measure_prepare_ceiling=0.5,
        rank_two_ceiling=0.75,
        random_swaps_B=rounded(random_swaps()),
        broken_BC_CD=broken,
        matter_B=rounded(f.mean(1)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
