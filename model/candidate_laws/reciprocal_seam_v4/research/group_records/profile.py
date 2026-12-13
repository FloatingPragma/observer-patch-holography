"""Separate charge profiles supplied at launch from profiles generated after release."""

import numpy as np
from ...dynamics import RATE, Sector
from .records import geometry
from ..contact_price import release
from ..free_records.box import cli
from ..tie_code.study import source


def reports(words, stride, cuts, launch, arrived):
    # One weak member in each triple. The tenth stock stays outside the first nine.
    ok = ((words[:, :9].reshape(-1, 3, 3) > 3).sum(axis=2) == 1).all(axis=1)
    ok &= words[:, 9] > 3
    ids = np.flatnonzero(ok)
    _, first, index = np.unique(
        np.where(words[ok] <= 3, 0, words[ok]) @ stride,
        return_index=True,
        return_inverse=True,
    )
    index = index.ravel()
    # Project each resolved placement separately onto the 48-word tensor.
    # The source sign is constant up to the colour determinant within a layout.
    bra = np.sign(launch[ids].sum(axis=1)) / np.sqrt(48)
    assert np.allclose(np.bincount(index, weights=bra**2), 1)
    q = np.diff(cuts[:, [2, 5, 8]], axis=1)
    charges = np.column_stack((cuts[:, 2], q)) / 3

    def read(v, population, released):
        rows = {}
        for k, name in enumerate(("N", "P")):
            variants = {}
            for arm, j in (
                ("signed", [k]),
                ("equal_coherent", [8 + k]),
                ("cycle_plus", [10 + k]),
                ("cycle_minus", [12 + k]),
                ("cycle_mix", [10 + k, 12 + k]),
                ("equal", list(range(2 + 3 * k, 5 + 3 * k))),
            ):
                z = v[:, j]
                rho = (abs(z) ** 2).mean(axis=1)
                coeff = np.zeros((index.max() + 1, len(j)), complex)
                np.add.at(coeff, index, z[ids] * bra[:, None])
                weights = (abs(coeff) ** 2).mean(axis=1)
                np.testing.assert_allclose(rho.sum(), 1, atol=1e-12, rtol=0)
                assert rho[words[:, 9] != 4 + k].sum() == 0
                # In the eleven-holder trial contact zero acts once. No later
                # gate through count two touches either of its endpoints.
                move = arrived if released else np.zeros_like(arrived)
                variants[arm] = dict(
                    first_moved=float(rho @ move),
                    three_pairs_and_no_gap=float(weights @ (1 - move[ids[first]])),
                    charges=(rho @ charges).tolist(),
                    one_weak_each=float(rho[ok].sum()),
                    three_pairs=float(weights.sum()),
                    charge_times_pass=(weights @ charges[ids[first]]).tolist(),
                )
            variants["copied_equal"] = (population[:, k] @ charges).tolist()
            rows[name] = variants
        return rows

    return read


def read(mounted=False):
    seats, priority, layers = release.paths(mounted)
    chart, _ = source(mounted)
    assert layers[:2] == [[6, 2], [7, 1, 5]]
    words, stride, codes, cuts, t, launch = release.setup()
    _, longer, order, matching = geometry(mounted)
    assert longer[1:] == seats and matching[:2] == [[7, 3, 0], [8, 2, 6]]
    x, y = longer[:2]
    arrived = np.zeros(6)
    for a in range(1, 6):
        contact = Sector(((x, y),), {x: 0, y: a}, (0,))
        arrived[a] = abs(contact.evolve(1)[1]) ** 2
    measure = reports(words, stride, cuts, launch, arrived[words[:, 0]])
    phase = np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None]
    gates = {
        k: release.block(k, RATE, words, stride, codes, cuts)
        for layer in layers[:2]
        for k in layer
    }
    # Equal weights also in the plane orthogonal to the uniform weak
    # amplitude. Undo the source signs already included in t.
    phase3 = np.exp(2j * np.pi * np.arange(3) / 3)
    cycle = (
        t.reshape(2, 3, -1).transpose(0, 2, 1) @ (phase3 * [-1, 1, -1] / np.sqrt(3))
    ).T
    records = {}
    for hold in (False, True):
        v = np.column_stack(
            (launch, t.T, np.sign(launch) / np.sqrt(3888), cycle, cycle.conj())
        )
        pop = (t**2).reshape(2, 3, -1).mean(axis=1).T
        rows = [measure(v, pop, False)]
        for layer in layers[:2]:
            v *= phase
            for k in layer:
                if hold and k in (2, 5):
                    continue
                stay, move, swap = gates[k]
                v = stay * v + (move * v)[swap]
                # Copy all sharp labels after each visit. A repeated pair stays put.
                transfer = np.where(
                    (words[:, k] != words[:, k + 1])[:, None], abs(move) ** 2, 0
                )
                pop = (1 - transfer) * pop + (transfer * pop)[swap]
            rows.append(measure(v, pop, True))
        records["held" if hold else "registered"] = rows
    return dict(
        vacancy_owner=x,
        vacancy_priority=order[0],
        first_move=arrived.tolist(),
        manifest_sha256=chart["manifest_sha256"],
        owners=seats,
        priorities=priority,
        records=records,
    )


if __name__ == "__main__":
    cli(read, __file__)
