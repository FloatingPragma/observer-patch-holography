"""Identify the same payment and clock rules for every sender from path tables."""

from flint import arb, arb_mat

from .reader import SOURCE, arms, senders


def select(m, rows, cols):
    return arb_mat([[m[int(i), int(j)] for j in cols] for i in rows])


def identity(n):
    return arb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def balance(h):
    # Midpoint elimination only chooses a change of basis. Reapply both
    # changes to the ORIGINAL interval data, including all rounding errors.
    left = identity(9)
    right = identity(9)
    for k in range(9):
        pivot = (left * h.mid() * right)[k, k].mid()
        s = abs(pivot).sqrt()
        for j in range(9):
            left[k, j] = (left[k, j] / s).mid()
            right[j, k] = (right[j, k] * s / pivot).mid()
        cur = left * h.mid() * right
        for i in range(k + 1, 9):
            for j in range(9):
                left[i, j] = (left[i, j] - cur[i, k].mid() * left[k, j]).mid()
                right[j, i] = (right[j, i] - right[j, k] * cur[k, i].mid()).mid()
    return left, right


def identify(raw, places):
    """Read the three payment updates and both upper calibration rates."""
    tables = {
        key: arb_mat([[arb(p, "1e-" + str(places)) for p in row] for row in table])
        for key, table in raw.items()
    }
    h = tables["empty"]
    left, right = balance(h)
    normal = left * h * right
    inv = normal.inv()
    start = left * select(h, range(9), [0])
    trace = select(h, [0], range(9)) * right * inv
    ops = {k: left * table * right * inv for k, table in tables.items()}
    x = ops["five"] * ops["two"].inv() ** 2
    xi = x.inv()
    y = {
        18: ops["base"] * xi,
        14: xi * ops["via14"] * xi**2,
        12: xi**4 * ops["via12"] * xi**5,
    }
    back = y[18].inv()
    j = back * ops["any"] * ops["base"].inv()
    held = back * ops["face"] * ops["now"].inv() * y[18] * (arb(165) / 75)
    now = back * ops["now"] * ops["base"].inv()
    # trace J = trace S / 3 as rows. Evaluate on the initial column.
    q = (trace * held * start)[0, 0] / (3 * (trace * j * start)[0, 0])
    relative = held * (1 / q)
    w = 165 * (trace * now * start)[0, 0] / (trace * relative**2 * start)[0, 0]
    d = w / (2 * q)
    assert 0 < q < d < 1 and normal.det() > 0
    return (start, trace, x, y, j, relative), d, q


def spectrum(model, d, q):
    """Two rates and the real cosine survive the similarity ambiguity."""
    start, trace, _, _, _, relative = model
    held = relative * q
    a, b, c = [(trace * (held**n) * start)[0, 0] for n in (1, 2, 3)]
    tot = (c - a * b) / (b - a * a)
    product = tot * a - b
    gap = (tot**2 - 4 * product).sqrt()
    low, high = (tot - gap) / 2, (tot + gap) / 2
    assert 0 < low < high < 1
    cosine = (held.trace() - low - 4 * high) / (4 * product.sqrt())
    return dict(
        empty=d,
        holding=q,
        lower=low,
        higher=high,
        angle=cosine.acos(),
        price=2 * (d / q).log(),
        admission=(high / low).log(),
    )


def maps(_, trace, x, y, j, relative):
    """Eliminate b as a waypoint. Each return through b includes both transfers."""
    moves = {}
    times = {}
    for k in senders():
        for target in arms(k):
            moves[k, int(target)] = x
        times[k, k] = trace * x
    at = trace * relative.inv() * j
    for k, m in y.items():
        for target in arms(k):
            if target != SOURCE:
                moves[k, int(target)] = m
        for target in y:
            moves[k, target] = j * m
        times[k, k] = trace * m
        times[k, SOURCE] = at * m
    return moves, times


def put(m, i, j, val):
    for k in range(val.nrows()):
        for col in range(val.ncols()):
            m[9 * i + k, 9 * j + col] = val[k, col]


def block(i):
    return range(9 * i, 9 * i + 9)


def solve(model, d, q):
    """One inverse for all senders. Use each sender as an absorbing boundary."""
    start, trace = model[:2]
    moves, times = maps(*model)
    sites = [h for h in range(20) if h != SOURCE]
    n = 9 * len(sites)
    system = identity(n)
    reward = arb_mat(20, n)
    held_ticks = arb_mat(1, n)
    for (i, j), m in moves.items():
        submatrix = identity(9) - m if i == j else -m
        put(system, sites.index(j), sites.index(i), submatrix)
    for (i, j), row in times.items():
        for u in range(9):
            reward[j, 9 * sites.index(i) + u] = row[0, u]
    for k in model[3]:
        # A specific payment k -> source -> k has update J Y_k.
        # Its weight also gives 2 d / 165 times the expected ready
        # answers at the source during that stay, counting every exit.
        row = trace * moves[k, k]
        for u in range(9):
            held_ticks[0, 9 * sites.index(k) + u] = row[0, u]
    # Rather than assume an inverse on the null space, kill visits to
    # that holder and reintroduce it for every other stopping choice.
    root = sites.index(0)
    idx = list(block(root))
    rest = [k for k in range(n) if k not in idx]
    reduced = select(system, rest, rest).inv()
    green = arb_mat(n, n)
    for i, r in enumerate(rest):
        for j, c in enumerate(rest):
            green[r, c] = reduced[i, j]
    # Solve (I-T)u = initial outside the receiver with u_receiver=0.
    # The border is at most 18 by 18, whatever the stopping home.
    out = {}
    allrows = range(n)
    send = select(system, idx, allrows)
    init = select(system, allrows, idx)
    shift = green * init
    lift = select(identity(n), allrows, idx) - shift
    for a in senders():
        launch = arb_mat(n, 3)
        ends = [int(i) for i in arms(a)]
        for col, h in enumerate(ends):
            for i in range(9):
                launch[9 * sites.index(h) + i, col] = start[i, 0]
        u = green * launch
        if a != 0:
            stop = block(sites.index(a))
            gap = select(green, allrows, stop)
            join = arb_mat(
                [r + s for r, s in zip(lift.tolist(), gap.tolist(), strict=True)]
            )
            lhs = arb_mat(
                (send * join).tolist() + select(join, stop, range(18)).tolist()
            )
            rhs = arb_mat(
                (select(launch, idx, range(3)) - send * u).tolist()
                + (-select(u, stop, range(3))).tolist()
            )
            u += join * lhs.solve(rhs)
        P = arb_mat(
            [
                (
                    trace * moves[h, a] * select(u, block(sites.index(h)), range(3))
                ).entries()
                for h in ends
            ]
        ).transpose()
        holds = (reward * u).transpose() * (165 / (2 * d * q))
        ticks = arb_mat([[d * sum(holds[i, j] for j in range(20))] for i in range(3)])
        source = (held_ticks * u).transpose() * (165 / (2 * d))
        out[a] = P, ticks, holds, source
    return out
