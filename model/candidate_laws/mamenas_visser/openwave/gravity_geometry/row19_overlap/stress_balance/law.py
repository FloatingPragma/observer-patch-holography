"""Observer laws for the open-loop return and the terminal, two-material balance."""

from itertools import product
import math

WORDS = ((0, 1), (0, 2), (1, 1), (1, 2))
WEIGHTS = {"low": (29, 19, 19, 5), "high": (35, 13, 13, 11)}
SEEDS = (19764017, 19764041)
N = 2**30
TIMEOUT = 32
FAMILY = 2048
IDENTITY = [[int(i == j) for j in range(3)] for i in range(3)]


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def cross(x, y):
    return [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ]


def matvec(a, x):
    return [dot(row, x) for row in a]


def matmul(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def rotation(cfg, edge):
    a, b = (cfg["ports"][i % 12] for i in edge)
    k = [
        -cfg["theta"] * (math.sqrt(2) * (x + y) / 4 + z / 4)
        for x, y, z in zip(a, b, cross(a, b))
    ]
    angle = math.sqrt(dot(k, k))
    if angle < 1e-14:
        return [0, 0, 0], IDENTITY
    n = [x / angle for x in k]
    x, y, z = n
    skew = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    c, s = math.cos(angle), math.sin(angle)
    turn = [
        [c * IDENTITY[i][j] + s * skew[i][j] + (1 - c) * n[i] * n[j] for j in range(3)]
        for i in range(3)
    ]
    return n, turn


def arrival(turn, value, active):
    total = [0.0] * len(value)
    for k in range(1, TIMEOUT + 1):
        rotated = turn(value)
        value = [(1 - active) * x + active * y for x, y in zip(value, rotated)]
        total = [x + 2**-k * y for x, y in zip(total, value)]
    return [x / (1 - 2**-TIMEOUT) for x in total]


def unflatten(v):
    return [v[j : j + 3] for j in (0, 3, 6)]


def transition(cfg, active, returned):
    axis, _ = rotation(cfg, (0, 5))
    vec = axis[:]
    moment = [a * b for a in axis for b in axis]
    edges = list(zip(cfg["route"][1:], cfg["route"][2:]))
    for edge in edges + edges[::-1] if returned else []:
        _, r = rotation(cfg, edge)
        rt = list(zip(*r))
        vec = arrival(lambda v: matvec(r, v), vec, active)
        moment = arrival(
            lambda v: sum(matmul(matmul(r, unflatten(v)), rt), []), moment, active
        )
    mu = dot(axis, vec)
    nu = dot(axis, matvec(unflatten(moment), axis))
    plus, minus, mid = (1 + 2 * mu + nu) / 4, (1 - 2 * mu + nu) / 4, (1 - nu) / 2
    return [[plus, mid, minus], [mid, nu, mid], [minus, mid, plus]]


def source_table(cfg, arm, returned, erased=False, source_sign=None):
    weights = [x / 72 for x in WEIGHTS[arm]]
    table = [[0.0] * 3 for _ in range(3)]
    matrices = {a: transition(cfg, a, returned) for a in (0.5, 15 / 32)}
    for (i, j), prob in zip(WORDS, weights):
        if source_sign is not None:
            prob *= int(source_sign == 1) if i == j else 0.5
        trans = matrices[0.5 if i == j else 15 / 32]
        for a, b in ((i, j), (j, i)):
            for k in range(3):
                table[a][k] += prob * trans[k][b] / 2
    if erased:
        # Independent delivered specimens share the *separately known one-port*
        # diagonal. Their auxiliary like-stock comparisons see its actual purity.
        marginal = [1 / 3, 1 / 2, 1 / 6]
        active = (1 - (1 - 7 / 18) / 8) / 2
        mobile = matvec(transition(cfg, active, returned), marginal)
        table = [[x * y for y in mobile] for x in marginal]
    return table


def all_events(table, enabled=True):
    """Incoming levels, sign, two material exit levels. Both potential settings commute."""
    result = {}
    for a, b in product(range(3), repeat=2):
        prob = table[a][b]
        if not enabled or a == b:
            result[(a, b, 1, a, b)] = prob
        else:
            for sign in (-1, 1):
                for c, d in ((a, b), (b, a)):
                    result[(a, b, sign, c, d)] = prob / 4
    return result


def marks(event):
    a, b, _, c, d = event
    left, right = c - a, d - b
    return dict(
        left=left,
        right=right,
        incidence=int(left != 0),
        absolute=abs(left),
        squared=left * left,
        pair_work=left * left + right * right,
    )


def expectations(events, survival):
    totals = dict.fromkeys(marks((0, 0, 1, 0, 0)), 0.0)
    for event, prob in events.items():
        for name, value in marks(event).items():
            totals[name] += prob * value * survival
    return totals


def halfwidth(width=1, n=N):
    return width * math.sqrt(math.log(2 * FAMILY / 0.01) / (2 * n))
