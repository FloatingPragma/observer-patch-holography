"""Optional larger replay starting before the initial record on the two low lines."""

import numpy as np

from . import mobility_probe as m

c = m.f.a.c


def low(side):
    if side == "N":
        data, columns, _ = c.mobile.lift()
    else:
        data, columns = c.lift(np.column_stack([v for _, _, v in c.basis()[-1][:2]]))
    w = data[0]
    guide = c.Positive(data)
    steps = [guide.layer(row) for row in m.f.s.LAYERS]
    initial = steps[1] @ (steps[0] @ columns.reshape(-1, 2))
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + guide.signs[j]) / 2
    ray = np.linalg.eigh(even)[1][:, -1]
    for h, n in [(9, 13), (0, 21)]:
        start = m.words(w, h)
        pre = np.einsum("i,xij->xj", ray, initial.reshape(-1, 5, 2)[start])
        x = np.zeros((len(w), 5, 36), complex)
        x[start] = ray[:, None] * np.eye(36)[:, None, :]
        live = x.reshape(-1, 36)
        for k in range(n):
            live = steps[(2 + k) % 4] @ live
        stop = live.reshape(-1, 5, 36)[m.words(w, 9 - h)]
        a = np.einsum("i,xij->xj", ray, stop).diagonal()
        # A distinct classical flag for each initial layout. Never add amplitudes across flags.
        joint = a[:, None] * pre
        yield [h, *(np.linalg.svd(t, compute_uv=False)[-1] ** 2 for t in (pre, joint))]


if __name__ == "__main__":
    for name in "NP":
        for row in low(name):
            print(name, *row, flush=True)
