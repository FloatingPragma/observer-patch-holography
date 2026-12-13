"""Three exchange signs together on a displaced ten, with a return control."""

import numpy as np

from . import crossing_reference as c

e = c.e
BONDS = (3, 4, 5, 6)


def apparatus(data, spaces, ids, price, layers):
    w = data[0]
    swaps, d = e.projection()
    odd = [(np.eye(5) - s) / 2 for s in swaps]
    outer = odd[0] @ odd[4]
    turns = [np.eye(5) - (1 + 1j) * p for p in odd]
    gates = [e.m.gate(i, data, turns) for i in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    assert np.array_equal(spaces[[0, -1]], [np.arange(10), np.arange(2, 12)])
    targets = ids[[0, -1]].transpose(1, 0, 2, 3).reshape(2, -1)
    seats = np.nonzero(w == 1)[1].reshape(-1, 6)
    rows = {}
    for j in BONDS:
        mask = (seats[:, 2] == j) & (seats[:, 3] == j + 1)
        rows[j] = [h[mask[h]] for h in targets]

    def sweep(x, compare=True):
        n = x.shape[-1]
        means = np.zeros((2, 2, n, n), complex)
        for layer in layers:
            if compare:
                for j in layer:
                    if j in rows:
                        for k, h in enumerate(rows[j]):
                            z = outer @ x[h]
                            for r, y in enumerate((z, odd[2] @ z)):
                                flat = y.reshape(-1, n)
                                means[k, r] += flat.conj().T @ flat / len(BONDS)
            x *= phase
            for j in layer:
                gates[j](x)
        return means

    def control(before):
        # First vacancy between teams. A sharp layout check four counts later
        # preserves all colour alternatives, including the first crossing.
        initial = ["051110151144", "051110141145"]
        later = ["050111151144", "050111141145"]

        def index(s):
            return np.flatnonzero((w == list(map(int, s))).all(1)).item()

        x = np.zeros((len(w), 5, 2), complex)
        ii, jj = [index(s) for s in initial], [index(s) for s in later]
        assert c.r.masks(w)["balanced_vacancy"][ii].all() and min(price[ii]) > 12
        source = abs(d @ before[ii]) ** 2
        x[ii, :, [0, 1]] = d
        sweep(x, False)
        pass_rows = x[jj, :, [0, 1]]
        x[:] = 0
        x[jj, :, [0, 1]] = pass_rows
        means = sweep(x)
        x[:] = 0
        x[jj, :, [0, 1]] = np.linalg.norm(pass_rows, axis=1)[:, None] * d
        reset = sweep(x)
        return dict(
            initial=initial,
            launch_probability=source.tolist(),
            reset_outer=[float(reset[j, 0, j, j].real) for j in range(2)],
            reset_three=[float(reset[j, 1, j, j].real) for j in range(2)],
            middle=later,
            mark=(abs(pass_rows) ** 2).sum(1).tolist(),
            outer=[float(means[j, 0, j, j].real) for j in range(2)],
            all_three=[float(means[j, 1, j, j].real) for j in range(2)],
        )

    return sweep, control


def read(mounted=False):
    chart = e.m.route(12, mounted)
    data, spaces, ids = e.m.sector(12)
    v, price, _, _ = e.setup(data, spaces, ids)
    sweep, control = apparatus(data, spaces, ids, price, chart["layers"])
    rows = {}
    for t in range(0, 49, 4):
        if t == 36:
            counter = control(v)
        m = sweep(v, t in (32, 36, 40, 44, 48))
        if t >= 32:
            rows[str(t)] = c.record(
                {
                    f"{label}_{reading}": m[k, r]
                    for k, label in enumerate(("N", "P"))
                    for r, reading in enumerate(("outer", "three"))
                }
            )
    return dict(
        manifest=e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        bonds=list(BONDS),
        unit=10**9,
        trials=rows,
        control=counter,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
