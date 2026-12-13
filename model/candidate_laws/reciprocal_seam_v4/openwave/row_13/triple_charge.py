"""A fixed terminal receiver with separate charge reports on the three triples."""

import numpy as np

from . import veto as v

END = 64
RATE = 0.00006


def charges(side, minority):
    # Three occupied ranks at a time, in thirds of e. Include the companion.
    triple = [3 * side - 1] * 3
    triple[minority] = 2 - 3 * side
    return [*triple, -3 * side]


def select(side, minority, end, split, free):
    mask = (np.arange(2430) // 27) % 3 == minority
    f = free[mask, : 6 * (end // 4)]
    right = np.arange(f.shape[1]) % 6 == 3 * side + minority
    return mask, split[mask], f, right


def basis(x):
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    n = int(sum(s > v.CUT))
    assert s[n - 1] > 1e-8 and s[n] < 1e-11
    return u[:, :n], float(s[n - 1])


def reader(b, f, right):
    p, bp = basis(b)
    y = v.remove(p, f)
    q, qp = basis(y[:, ~right])
    z = v.remove(q, y[:, right])
    g = z.conj().T @ z
    price = float(np.linalg.eigvalsh(g)[0])
    assert price > 0.000068
    lift = np.linalg.solve(g, z.conj().T).conj().T
    r = np.sqrt(RATE) * v.remove(p, v.remove(q, lift)).conj().T
    norm = float(np.linalg.norm(r, 2))
    assert norm < 0.94
    return r, dict(
        split_rank=p.shape[1],
        wrong_rank=q.shape[1],
        split_singular=bp,
        wrong_singular=qp,
        retained_minimum=price,
        norm=norm,
    )


def certificate(correct, wrong, split):
    error = np.sqrt(6 * wrong) + np.sqrt(16 * (END + 1) * split)
    return float(max(0.0, np.sqrt(correct) - error) ** 2)


def limits(a):
    return np.linalg.eigvalsh(a.conj().T @ a)[[0, -1]].tolist()


def age_key(t):
    return ("floor" + str((-t) % 4), t) if t % 4 != 1 else ("floor0", t - 1)


def read_blocks(chart, blocks):
    out = np.empty((96, 96), complex)
    floor = np.empty((96, 784), complex)
    controls = {k: [] for k in ("free68", "free72", "cost12_age68", "cost14_age64")}
    rows = []
    for side in range(2):
        split, free, *_ = v.columns(blocks, side, END)
        for m in range(3):
            mask, b, f, right = select(side, m, END, split, free)
            r, stats = reader(b, f, right)
            out[right] = r @ f
            floor[right] = r @ b
            for key, name, t in (
                ("free68", "F", 68),
                ("free72", "F", 72),
                ("cost12_age68", "floor0", 68),
                ("cost14_age64", "higher", 64),
            ):
                controls[key].append(r @ blocks[name][t][side, mask])
            rows.append(dict(thirds=charges(side, m), **stats))
    # Independent calibration trials include each integer age. The fourth
    # matching acts by a common phase on the original split at two vacancies.
    ages = [
        (name, t)
        for name in ("floor0", "floor1", "floor2")
        for t in blocks[name]
        if t <= END
    ]
    costs = np.sum(abs(floor.reshape(96, -1, 16)) ** 2, axis=(0, 2))
    challenge = sum(costs[ages.index(age_key(t))] for t in range(END + 1))
    good = abs(out.diagonal()) ** 2
    error = out - np.diag(out.diagonal())
    wrong = np.sum(abs(error.reshape(96, -1, 6)) ** 2, axis=(0, 2)) / 6
    # At 68 one bad class suffices. At 72 check all six.
    ranks = {}
    for n in (68, 72):
        margins = []
        for side in range(1 if n == 68 else 2):
            split, free, *_ = v.columns(blocks, side, n)
            for m in range(1 if n == 68 else 3):
                _, b, f, right = select(side, m, n, split, free)
                bank = np.column_stack((b, f[:, ~right]))
                s = np.linalg.svd(bank, compute_uv=False)
                margins.append(float(s[793 if n == 68 else 809]))
        ranks[str(n)] = margins
    return dict(
        **chart,
        horizon=END,
        rate=RATE,
        cut=v.CUT,
        banks=rows,
        correct_limits=[float(good.min()), float(good.max())],
        max_mean_wrong=float(max(wrong)),
        split_mean=float(challenge / (16 * (END + 1))),
        split_residual=float(np.linalg.norm(floor)),
        output_residual=float(np.linalg.norm(out - np.sqrt(RATE) * np.eye(96))),
        controls={k: limits(np.vstack(a)) for k, a in controls.items()},
        rank_witness=ranks,
        monitored_lower=certificate(0.0000599, 1e-9, 1e-9),
    )


def read(mounted=False):
    return read_blocks(*v.signals(mounted))


if __name__ == "__main__":
    v.e.cli(read, __file__)
