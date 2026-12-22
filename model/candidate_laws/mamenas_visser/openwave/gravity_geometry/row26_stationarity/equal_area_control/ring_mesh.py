"""Convex two-ring meshes with independent rims. Supports mpmath scalar and interval arithmetic."""


class Jet:
    def __init__(self, v, d=None):
        self.v = v
        self.d = [0] * 5 if d is None else d

    def __add__(self, other):
        b = lift(other)
        return Jet(self.v + b.v, [x + y for x, y in zip(self.d, b.d, strict=True)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, [-v for v in self.d])

    def __sub__(self, other):
        return self + -lift(other)

    def __rsub__(self, other):
        return lift(other) + -self

    def __mul__(self, other):
        b = lift(other)
        return Jet(
            self.v * b.v,
            [self.v * y + b.v * x for x, y in zip(self.d, b.d, strict=True)],
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = lift(other)
        return Jet(
            self.v / b.v,
            [(x - self.v / b.v * y) / b.v for x, y in zip(self.d, b.d, strict=True)],
        )


def lift(x):
    return x if isinstance(x, Jet) else Jet(x)


def root(ctx, x):
    v = ctx.sqrt(x.v)
    return Jet(v, [y / (2 * v) for y in x.d])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def sub(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def egroup(edge):
    a, b = edge
    if 10 in edge:
        return 0
    if 11 in edge:
        return 1
    if a < 5 and b < 5:
        return 2
    if a >= 5 and b >= 5:
        return 3
    return 4


def body(ctx, lengths, certify=False):
    H = [Jet(x, [int(i == k) for i in range(5)]) for k, x in enumerate(lengths)]
    u, v, top, bot, c = H
    s1 = ctx.sin(ctx.pi / 5)
    s2 = ctx.sin(2 * ctx.pi / 5)
    cos = ctx.cos(ctx.pi / 5)
    rt = top / (2 * s1)
    rb = bot / (2 * s1)
    height = root(ctx, c * c - rt * rt - rb * rb + rt * rb * (2 * cos))
    hu = root(ctx, u * u - rt * rt)
    hl = root(ctx, v * v - rb * rb)
    A = (
        (
            top * (root(ctx, u * u - top * top / 4) + root(ctx, c * c - top * top / 4))
            + bot
            * (root(ctx, v * v - bot * bot / 4) + root(ctx, c * c - bot * bot / 4))
        )
        * 5
        / 2
    )
    V = (
        height * ((rt * rt + rb * rb) * s2 + rt * rb * (2 * s1)) * 5 / 6
        + (rt * rt * hu + rb * rb * hl) * (5 * s2) / 6
    )
    pts = []
    for shift, z, r in ((0, height.v / 2, rt.v), (1, -height.v / 2, rb.v)):
        for i in range(5):
            a = (2 * i + shift) * ctx.pi / 5
            pts.append([r * ctx.cos(a), r * ctx.sin(a), z])
    pts.extend([[0, 0, height.v / 2 + hu.v], [0, 0, -height.v / 2 - hl.v]])
    normals = {}
    faces = []
    for i in range(5):
        j = (i + 1) % 5
        faces.extend([(10, i, j), (11, 5 + j, 5 + i), (i, 5 + i, j), (5 + i, 5 + j, j)])
    for i, j, k in faces:
        a, b, d = (pts[q] for q in (i, j, k))
        norm = cross(sub(b, a), sub(d, a))
        den = ctx.sqrt(dot(norm, norm))
        norm = [w / den for w in norm]
        if certify:
            assert all(
                dot(norm, sub(pts[q], a)) < 0 for q in range(12) if q not in (i, j, k)
            )
        for e in ((i, j), (j, k), (k, i)):
            normals.setdefault(tuple(sorted(e)), []).append(norm)
    gc = [0] * 5
    for e, (a, b) in normals.items():
        x = dot(a, b)
        angle = ctx.atan2(ctx.sqrt(1 - x * x), x)
        gc[egroup(e)] += angle / 2
    C = dot(lengths, gc)
    return [A.v, V.v, C], [A.d, V.d, gc]


def named(e, north):
    if 0 in e:
        return 0
    if 3 in e:
        return 1
    if set(e) <= north:
        return 2
    if set(e).isdisjoint(north):
        return 3
    return 4


def expanded(x, t):
    tau = t * 9 / 640
    return [x[0], x[1], x[2] + tau, x[2] - tau, x[2]]


def base_j(ctx, j):
    return ctx.matrix([[r[0], r[1], r[2] + r[3] + r[4]] for r in j])
