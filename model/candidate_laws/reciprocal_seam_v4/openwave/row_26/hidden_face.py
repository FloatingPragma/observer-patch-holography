"""Recover the signed two-stroke work from electric increments outside BK and DL."""

from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

from . import paired_work as pw

OUT = Path(__file__).with_suffix(".json")
# Oriented receiver links, with a common address prefix removed.
LINKS = tuple(
    (1597170000 + x, 1597170000 + y)
    for x, y in (
        (7767, 7764),
        (7786, 7765),
        (7765, 7767),
        (7435, 7432),
        (7432, 7764),
        (7415, 7414),
        (7414, 7737),
        (7743, 7741),
        (7737, 7742),
        (7730, 7742),
        (7790, 7785),
        (7789, 7786),
        (7781, 7770),
        (7456, 7459),
    )
)
YX = 1


class Panel:
    """The exterior tree and the five required rows of the free face map."""

    def __init__(self):
        self.faces, self.reg = pw.rail_work.survey()
        home = self.faces["homes"]
        self.pairs = tuple((home[x], home[y]) for x, y in pw.PAIRS)
        self.chart = g = pw.rail_flux.Chart(
            {i: r for i, *r in json.loads(pw.rail_flux.OUT.read_text())["adjacency"]}
        )
        self.edges = tuple((g.face(x, y), g.face(y, x)) for x, y in LINKS)
        self.visible = set().union(*self.edges)
        assert len(self.visible) == len(self.edges) + 1
        touched = set().union(*self.pairs)
        assert touched.isdisjoint(set().union(*LINKS))

        def cell(i):
            x, k = self.faces["apertures"][i][0]
            return g.face(x, g.rows[x][k])

        self.left, self.ref, self.hidden, self.right = map(cell, (3, 6, 7, 8))
        self.outer, check = self.edges[YX]
        assert check == self.left
        assert self.hidden not in self.visible
        assert all(touched.intersection(edge) for edge in g.boundary[self.hidden])
        assert tuple((g.face(x, y), g.face(y, x)) for x, y in self.pairs) == (
            (self.hidden, self.left),
            (self.right, self.hidden),
        )
        self.sides = (self.left, self.right)
        self.stencil = {}
        for i in (*self.sides, self.ref, self.hidden, self.outer):
            self.stencil[i] = tuple(g.face(y, x) for x, y in g.boundary[i])
            assert set(self.stencil[i]) <= self.visible | {self.hidden}
        assert [g.area[i] for i in (*self.sides, self.ref, self.hidden)] == [1, 1, 2, 1]
        # Check the exact cancellations that permit every missing reading
        # to be replaced by zero, including the arbitrary common offset.
        unit = {i: F(i == self.hidden) for i in self.visible | {self.hidden}}
        flat = dict.fromkeys(unit, F(1))
        for i in self.sides:
            for blind in (unit, flat):
                assert self.forms(i, blind) == (0, 0, 0, 0, 0, 0)

    def U(self, i, z):
        return 2 * z[i] - sum(z[i] - z[k] for k in self.stencil[i]) / (
            9 * self.chart.area[i]
        )

    def forms(self, i, z):
        """l, lU, a, b, c, d in the exterior recovery proof."""
        h, r, o = self.hidden, self.ref, self.outer
        ui = self.U(i, z)
        p = z[self.left] - z[o]
        up = self.U(self.left, z) - self.U(o, z)
        t = z[i] - z[h]
        return (
            z[i] - z[r],
            ui - self.U(r, z),
            t + ui - self.U(h, z) + 20 * up,
            -20 * p,
            t + 9 * up,
            -9 * p,
        )

    def differences(self, row):
        """Solve along oriented edges. The reference and hidden face both get zero."""
        z = {self.ref: F(), self.hidden: F()}
        todo = dict(zip(self.edges, map(F, row), strict=True))
        while todo:
            before = len(todo)
            for (a, b), m in list(todo.items()):
                if a in z:
                    z[b] = z[a] - m
                elif b in z:
                    z[a] = z[b] + m
                else:
                    continue
                del todo[a, b]
            assert len(todo) < before
        return z

    def infer(self, rows):
        """Two dates require a uniform magnetic start. Four allow any start."""
        if len(rows) not in (2, 4):
            raise ValueError("need two or four dates")
        short = len(rows) == 2
        z = [self.differences(row) for row in rows[:3]]
        if not short:
            (last,) = rows[3]
            fourth = [F()] * len(LINKS)
            fourth[YX] = F(last)
            z.append(self.differences(fourth))
        readings = [[self.forms(i, v) for v in z] for i in self.sides]

        def source(values):
            one, two = values[:2]
            if short:
                return one[1] - two[0]
            return one[0] + values[2][0] - two[1]

        sb, sd = map(source, readings)
        s = dict.fromkeys(self.visible, F())
        s.update({self.left: sb, self.right: sd, self.hidden: -sb - sd})

        def contrast(i, values):
            one, two = values[:2]
            b = self.forms(i, s)[3]
            t = s[i] - s[self.hidden]
            if short:
                return one[2] + two[3] + b - t
            three, four = values[2:]
            return one[3] + two[2] - two[5] + three[3] - three[4] - four[5] + t - b

        return (
            -9 * sb,
            9 * sd,
            *(contrast(i, v) for i, v in zip(self.sides, readings, strict=True)),
        )

    def sensitivity(self, n):
        """Exact worst error per unit component error, for each linear reading."""
        blank = [[F() for _ in LINKS] for _ in range(min(n, 3))]
        if n == 4:
            blank.append([F()])
        norms = [F()] * 4
        joint = F()
        counts = []
        for row in blank:
            count = 0
            for k in range(len(row)):
                row[k] = F(1)
                col = self.infer(blank)
                row[k] = F()
                norms = [a + abs(b) for a, b in zip(norms, col, strict=True)]
                joint += 3 * abs(col[2] + col[3])
                count += any(col)
            counts.append(count)
        return dict(
            nonzero=counts,
            l1=list(map(str, norms)),
            work_over_chi=str(joint),
            strict_error=str(min(F(1, 2) / max(norms[:2]), 3 / joint)),
        )


def prices(values):
    j, k, db, dd = values
    return pw.CHI * (j * db - k * dd), pw.CHI * (j * j + k * k + (j - k) ** 2) / 9


def add(E, edge, x):
    E[edge] += x
    E[edge[::-1]] -= x


def initial(panel, name):
    return launch(panel, pw.TYPES, pw.LOOPS[name])


def launch(panel, types, loops):
    """Gauss-balanced tree from the matched launch, then divergence-free loops."""
    g = panel.chart
    h = panel.faces["homes"]
    guide = [h[v] for v in pw.ORDER]
    q = [pw.CHARGE_THIRDS[k] for k in types]
    E = defaultdict(F)
    for i, j, *_ in reversed(panel.reg["edges"]):
        add(E, (guide[i], guide[j]), -q[j])
        q[i] += q[j]
    add(E, (h["G"], 1597177765), q[0])
    for x, y, n in loops:
        for edge in g.boundary[g.face(x, y)]:
            add(E, edge, n)
    return E


def replay(panel, name, start=0, *, jumps=None, delay=False):
    """Exact forward electric and integrated magnetic writes on the causal stencil."""
    g = panel.chart
    E = initial(panel, name)
    for k, link in enumerate(LINKS):
        list(g.series(link, 3 if k == YX else 2))
    for link in panel.pairs:
        list(g.series(link, 2))
    b = [F()] * len(g.area)
    b[panel.left] = F(start)
    b[panel.hidden] = -F(start)
    rows = []
    work = F()
    labels = {v: pw.TYPES[pw.ORDER.index(v)] for v in "BKDL"}
    for n in range(1, 5):
        taps = LINKS if n < 4 else (LINKS[YX],)
        before = [E[link] for link in taps]
        for i, boundary in enumerate(g.boundary):
            b[i] -= sum(E[edge] for edge in boundary) / 3
        z = [v / (3 * a) for v, a in zip(b, g.area, strict=True)]
        for i, boundary in enumerate(g.boundary):
            for edge in boundary:
                add(E, edge, z[i])
        if n in (1, 2 + delay):
            for k, edge in enumerate(panel.pairs):
                x, y = pw.PAIRS[k]
                if jumps is None:
                    step = pw.swap_term(labels[x], labels[y], E[edge])
                    labels[x], labels[y] = step.left, step.right
                    j = step.flux - E[edge]
                else:
                    # Linear current probes only, without a material identification.
                    j = F(jumps[k]) * (1 if n == 1 else -1)
                change = z[g.face(*edge)] - z[g.face(*edge[::-1])]
                work += pw.CHI * j * (2 * E[edge] + j - change)
                add(E, edge, j)
        rows.append([E[edge] - old for edge, old in zip(taps, before, strict=True)])
    return rows, work


def report():
    panel = Panel()
    cases = {}
    local = json.loads(pw.OUT.read_text())
    for name in pw.LOOPS:
        series, work = replay(panel, name)
        value = panel.infer(series)
        assert value == panel.infer(series[:2])
        predicted, pulse = prices(value)
        setting = local["settings"][name]
        assert work == predicted == F(setting["work"])
        assert pulse == F(setting["pulse"])
        assert abs(float(work / pulse) - setting["ratio"]) < 1e-13
        cases[name] = dict(
            increments=[list(map(str, r)) for r in series],
            readings=list(map(str, value)),
            work=str(work),
            pulse=str(pulse),
            ratio=str(work / pulse),
            material_ratio=setting["ratio"],
        )
    elsewhere, control = replay(panel, "I", start=3)
    actual = panel.infer(elsewhere)
    naive = panel.infer(elsewhere[:2])
    assert prices(actual)[0] == control and naive != actual
    cases["I changed start"] = dict(
        b_left=3,
        b_hidden=-3,
        increments=[list(map(str, r)) for r in elsewhere],
        readings=list(map(str, actual)),
        work=str(control),
        assuming_zero=list(map(str, naive)),
    )
    return dict(
        release=local["release"],
        manifests=local["manifests"],
        links=LINKS,
        last_link=LINKS[YX],
        readings=["j_BK", "j_DL", "D3-D7", "D8-D7"],
        cases=cases,
        sensitivity={str(n): panel.sensitivity(n) for n in (2, 4)},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
