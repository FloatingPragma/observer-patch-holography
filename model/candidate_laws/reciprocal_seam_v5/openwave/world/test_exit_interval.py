"""Check the cumulative exit sign without a sector exponential.

Build each launch's links by carrying one lower from observer 0, so the
exterior balance is common within a word. At each list end ask every
outside holder whether it has the lower. On success (all outside answers
are 4) the exterior labels agree and even all cuts touching the exterior
agree. Keep the unnormalized inside amplitudes for that one record only.
The missing squared norm counts every exit, with no conditioning.
"""

from mpmath.ctx_iv import MPIntervalContext

from . import stress


def geometry(names, edges, word):
    chosen = [k for k in range(len(edges)) if k not in stress.MAIN]
    links = [edges[k] for k in chosen]
    root = names.index(1118)
    fields = {root: [word[k] for k in chosen]}
    depths = {root: 0}
    queue = [root]
    for i in queue:
        for k, (a, b) in enumerate(links):
            if i not in (a, b):
                continue
            j = b if i == a else a
            if j in fields:
                continue
            fields[j] = fields[i].copy()
            fields[j][k] += 3 if i == a else -3
            depths[j] = depths[i] + 1
            queue.append(j)
    assert len(queue) == len(links) + 1 == 15
    inside = [i for i in queue if depths[i] <= 2]
    assert sorted(names[i] for i in inside) == [
        785,
        790,
        1106,
        1107,
        1113,
        1115,
        1117,
        1118,
        1119,
    ]
    for i in inside:
        labels = tuple(5 if i == j else 4 for j in range(15))
        [((stock, flux, _), amp)] = stress.law.primary(labels, links, fields[i]).items()
        assert stock == labels and flux == tuple(fields[i]) and amp == 1
        for k, (a, b) in enumerate(links):
            if a not in inside or b not in inside:
                assert flux[k] == fields[root][k]

    layers = []
    ready = [0] * 15
    for a, b in links:
        step = max(ready[a], ready[b])
        if step == len(layers):
            layers.append([])
        layers[step].append((a, b))
        ready[a] = ready[b] = step + 1
    assert len(layers) == 6
    return inside, layers, [sum(x * x for x in fields[i]) for i in range(15)]


def exits(names, edges, word, iv):
    inside, layers, price = geometry(names, edges, word)
    energy = [iv.mpf(v) / 108 for v in price]
    g = iv.pi / 4
    # Construct one list, row by row. Each active two-order block
    # includes the price of all the links, including those waiting.
    rows = [[iv.mpc(int(i == j)) for j in inside] for i in range(15)]
    for layer in layers:
        active = dict(layer) | {b: a for a, b in layer}
        out = []
        for i, e in enumerate(energy):
            if i not in active:
                out.append([iv.exp(-1j * e) * z for z in rows[i]])
                continue
            j = active[i]
            d = (energy[j] - e) / 2
            w = iv.sqrt(g * g + d * d)
            phase = iv.exp(-1j * (e + d + g))
            stay = phase * (iv.cos(w) + 1j * d * iv.sin(w) / w)
            hop = phase * 1j * g * iv.sin(w) / w
            out.append(
                [stay * x + hop * y for x, y in zip(rows[i], rows[j], strict=True)]
            )
        rows = out

    # The columns are nine separate launches. Multiplication of the
    # restricted matrix keeps interference across the surviving positions.
    block = [rows[i] for i in inside]
    power = block
    result = {}
    for n in range(1, 17):
        if n > 1:
            power = [
                [
                    sum(a * b for a, b in zip(row, col, strict=True))
                    for col in zip(*power, strict=True)
                ]
                for row in block
            ]
        if n in (1, 2, 3, 15, 16):
            result[n] = 9 - sum(abs(x) ** 2 for row in power for x in row)
    return result


def test_exit_sum_reverses():
    names, edges, rows = stress.panel()
    words = list(stress.selected(rows, edges))
    assert [(w[11], w[15]) for w in words] == [(0, 0), (0, -4), (-3, 0), (-3, -4)]
    # The second bit is off the tree.
    for a, b in (words[:2], words[2:]):
        assert a[:15] == b[:15] and 15 in stress.MAIN
    iv = MPIntervalContext()
    iv.dps = 42
    a, b = (exits(names, edges, w, iv) for w in words[::2])
    delta = {n: b[n] - a[n] for n in a}
    assert all(abs(delta[n]) < 1e-19 for n in (1, 2))
    assert abs(delta[3] - iv.mpf("0.00049910686368")) < 1e-13
    assert abs(delta[16] + iv.mpf("0.00820000093145")) < 1e-13
    assert delta[16] - delta[15] > 0  # Counting only the last exit changes the sign.
