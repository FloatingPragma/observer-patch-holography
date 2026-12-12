"""Two physically identical launches, compared to a second matched pair."""

import argparse
import json
import numpy as np
from . import kinetic as k
from .drive import HERE, COEFF, check


def mixture(control):
    choices = [(1 / 2, np.pi / 3), (1 / 2, -np.pi / 3)]
    if control:
        choices = [(2 / 3, 0), (1 / 6, 2 * np.pi / 3), (1 / 6, -2 * np.pi / 3)]
    indices = [
        w.index(k.r.BLUE)
        for w in k.r.WORDS
        if w.index(k.r.RED) in (1, 2) and w[:2].count(k.r.LOWER) == 1
    ]
    assert sorted(indices) == list(range(4))
    positions = np.array(indices)
    mat = np.zeros((4, 4), dtype=complex)
    for p, q in choices:
        arm = np.exp(1j * q * positions) * np.where(
            np.isin(positions, [0, 3]), -0.5, 0.5
        )
        mat += p * np.outer(arm, arm.conj())
    np.testing.assert_allclose(mat.imag, 0, atol=1e-15)
    return mat.real


def read(control, F):
    sites, edges, extra = k.inventory()
    initial = [w + extra for w, a in zip(k.r.WORDS, k.r.packet(0, 1), strict=True) if a]
    rho = mixture(control)

    def y(w):
        return k.axial(sites[w.index(k.r.RED)])

    def link(m):
        if not any(m):
            return -1
        assert sum(map(abs, m)) == 4
        return [(0, 1), (2, 3)].index(edges[next(i for i, x in enumerate(m) if x)])

    work = np.zeros((3, 2))
    movement = np.zeros(3)
    paths = [k.paths(w, edges) for w in initial]
    for i, w in enumerate(initial):
        for (target, write), a in paths[i].items():
            if target in initial:
                work[link(write), int(2 * abs(y(w) - y(target)))] += (
                    a * rho[i, initial.index(target)]
                )
            for j, v in enumerate(initial):
                for (end, other), b in paths[j].items():
                    if end != target:
                        continue
                    coeff = rho[i, j] * a * b * (2 * y(end) - y(w) - y(v))
                    if abs(coeff) > 1e-14:
                        net = tuple(x - z for x, z in zip(write, other, strict=True))
                        movement[link(net)] += coeff
    bins = [
        float(np.array([F, F, 1]) @ work @ [1, np.cos(q / 2)])
        for q in (0, np.pi, -np.pi, 2 * np.pi)
    ]
    np.testing.assert_allclose(movement[2], 0, atol=1e-14)
    np.testing.assert_allclose(work[:2, 1], 0, atol=1e-14)
    return dict(
        bins=bins,
        mobility=(bins[3] - bins[0]) / 8,
        source_fraction=work[:2, 0].sum(),
        weights=movement[:2].tolist(),
        rho=rho.tolist(),
    )


def data():
    receipt = json.loads((HERE / "readings.json").read_text())["fine"]
    F = receipt["gap"]
    main, control = [read(z, F) for z in (False, True)]
    np.testing.assert_allclose(main["bins"], control["bins"], atol=1e-14, rtol=0)
    rows = []
    for run in receipt["runs"]:
        if run["impulse"]:
            continue
        for row in run["rows"]:

            def acceleration(setting):
                return setting["source_fraction"] * (
                    np.array(setting["weights"]) @ [row["near"], row["far"]]
                )

            pred = -F * F * COEFF / (512 * row["R"] ** 2)
            rows.append(
                dict(
                    wait=run["wait"],
                    R=row["R"],
                    prediction=pred,
                    inward=-acceleration(main),
                    control_inward=-acceleration(control),
                    work_shift=row["shift"] * main["source_fraction"] ** 2,
                    ratio=acceleration(main) / pred,
                )
            )
    return dict(main=main, control=control, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = data()
    if parser.parse_args().verify:
        check(result, json.loads((HERE / "paired.json").read_text()))
        print("Verified matched work, recoil and opposite responses.")
    else:
        print(json.dumps(result, indent=2))
