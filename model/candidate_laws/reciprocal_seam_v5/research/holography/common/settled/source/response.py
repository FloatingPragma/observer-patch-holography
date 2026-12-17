"""Lift a hidden comparison to the completed Level 202 pass, including 796-799."""

import argparse
import json
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from math import log, pi

from . import opening as op

law = op.law
SHIFT = {346: -1, 340: 1, 390: -1, 396: 1}
STEP = F(1, 512)
MODES = ("crossed", "fixed", "shield")
GATES = (7, 9, 10, 11)


def values(row):
    return [
        (list(k) if isinstance(k, tuple) else k, str(w))
        for k, w in sorted(row.items())
        if w
    ]


def direct(rows, inner, pre, ext):
    """Minimal earlier closures for primary rates, before imposing the exterior guard."""
    out = Counter()
    for contact in (7, 11):
        targets = [inner[4], inner[contact]]
        edges = op.before(rows.__getitem__, targets)
        sites = sorted({h for _, x, y in edges for h in (x, y)})
        load = [rows[h]["visits"][0] for h in sites]
        order = [(sites.index(x), sites.index(y)) for _, x, y in edges]
        mass = F(0)
        for (final, fields, tape), amplitude in law.primary(
            load, order, [0] * len(edges)
        ).items():
            if fields[edges.index(inner[4])] != 3:
                continue
            p = F(1, 2 ** sum(abs(x - y) for _, _, x, y, _ in tape))
            assert abs(float(p) - abs(amplitude) ** 2) < 1e-14
            mass += p
            k = edges.index(inner[contact])
            out[contact, *tape[k][2:4], fields[k]] += 4 * p
        assert mass == F(1, 4)
    assert out[11, 1, 1, 0] == F(1, 4) and out[11, 1, 2, 0] == out[11, 1, 2, -3] == F(
        3, 8
    )
    assert out[7, 1, 1, 0] == F(3, 16) and out[7, 2, 1, 0] == out[7, 2, 1, 4] == F(
        9, 32
    )
    assert sum(t for (i, _), t in pre.items() if i == 1) == F(3, 4)
    assert ext == {(2,): F(3, 4), (6,): F(1, 4)}
    terminal = Counter()
    for probability, a, b in [(F(1, 4), 4, 5), (F(3, 8), 4, 6), (F(3, 8), 6, 4)]:
        for (y,), p in ext.items():
            branches = law.write(b, y)
            for z in branches:
                terminal[a, z.left] += probability * p / len(branches)
    assert terminal[4, 5] == F(7, 32)
    return {
        "guarded_symbols": values(out),
        "guarded_terminal_790_796": values(terminal),
    }


@dataclass
class Trial:
    field: int
    pivot: int
    ingress: int
    stays: bool
    base: F
    log: dict
    terminal: dict

    def effect(self, mode, retain):
        # Tangent in the selected probabilities at fixed arm and exterior input.
        if retain and not self.stays:
            return F(0)
        if mode == "crossed":
            raw = F(SHIFT[self.field], {346: 4, 340: 3, 390: 2, 396: 3}[self.field])
        elif self.field != 346:
            return F(0)
        elif mode == "fixed":
            raw = F({7: 1, 11: 1, 9: -2, 10: 0}[self.pivot], 12)
        else:
            assert mode == "shield"
            raw = F({7: -1, 11: 1, 9: 0, 10: 0}[self.pivot], 12)
        x, y = self.log[35, 796, 799][:2]
        return (
            raw
            * (F(1, 4) if y == 6 else F(3, 4))
            / (1 if retain else len(law.write(x, y)))
        )

    def symbol(self, k):
        x, y, _, _, f = list(self.log.values())[k]
        return law.LOADS[x], law.LOADS[y], f

    def read(self, h, reader):
        replies = []
        for (_, u, v), (x, y, b, c, f) in self.log.items():
            if h not in (u, v):
                continue
            if h == v:
                x, y, b, c, f = y, x, c, b, -f
            replies.append(
                {
                    "own": (x, b, f),
                    "joint": (law.LOADS[x], law.LOADS[y], f),
                    "both": (x, y, b, c, f),
                    "fields": f,
                }[reader]
            )
        return tuple(replies)


def alternatives(rows, inner, ext, words):
    """Every compatible branch of the four fields on the complete service list."""
    edges = sorted(inner + op.LATE)
    assert edges[:15] == inner[:15] and edges[16] == (35, 796, 799)
    initial = {h: rows[h]["visits"][0] for h in op.PANEL}
    initial.update({787: 1, 1104: 6, **op.GUARD})

    def walk(k, stock, p, events):
        if k == len(edges):
            [pivot] = [
                t for t in GATES if all(law.LOADS[x] == 1 for x in events[inner[t]][:2])
            ]
            a, b, c, d, _ = events[35, 796, 799]
            assert b == ingress and stock[799] == d
            assert stock[338] == 4 and stock[1161] == 4 and stock[788] == 2
            # The only exterior owner that might change is 799, with no later service.
            yield Trial(field, pivot, ingress, (a, b) == (c, d), 4 * p, events, stock)
            return
        edge = edges[k]
        _, u, v = edge
        x, y = stock[u], stock[v]
        options = law.write(x, y)
        for z in options:
            if edge in inner and z.flux != words[field][inner.index(edge)]:
                continue
            assert len(options) in (1, 2)
            item = x, y, z.left, z.right, z.flux
            yield from walk(
                k + 1,
                stock | {u: z.left, v: z.right},
                p / len(options),
                events | {edge: item},
            )

    for field in SHIFT:
        for (ingress,), prob in ext.items():
            yield from walk(0, initial | {799: ingress}, prob, {})


def delta(data, mode, keep, reader, factor=1):
    d = Counter()
    for row in data:
        d[reader(row)] += row.effect(mode, keep) * factor
    assert sum(d.values()) == 0
    return {k: t for k, t in d.items() if t}


def study(data, mode, keep, archive_guard=False):
    if archive_guard:
        data = [x for x in data if x.ingress == 6]
        assert not keep

    def shift(reader):
        return delta(data, mode, keep, reader, 4 if archive_guard else 1)

    def inc(reader):
        return shift(reader).get(True, F(0))

    for row in data:
        assert row.base >= STEP * abs(row.effect(mode, keep))
    fields = shift(lambda a: tuple(v[-1] for v in a.log.values()))
    replies = {}
    for reader in ("own", "joint", "both", "fields"):
        replies[reader] = [
            h
            for h in sorted(data[0].terminal)
            if shift(lambda a, h=h, m=reader: a.read(h, m))
        ]
    cut = {}
    for k in (7, 11):
        changes = shift(lambda a, k=k: a.symbol(k))
        assert changes[1, 1, 0] == (-1 if k == 7 and mode == "shield" else 1) * F(1, 12)
        assert len(changes) == 2
        cut[str(k)] = values(changes)
    transfer = inc(lambda a: a.log[35, 796, 799][-1] == 4)
    ready = inc(lambda a: (a.terminal[790], a.terminal[796]) == (4, 5))
    assert transfer == (0 if keep or archive_guard else -F(1, 32))
    assert ready == (F(1, 24) if archive_guard else F(1, 12) if keep else F(7, 96))
    if keep or archive_guard:
        assert all(not shift(lambda a, e=e: a.log[e][-1]) for e in data[0].log)
        if keep:
            assert not shift(
                lambda a: tuple(a.terminal[h] for h in (338, 788, 1161, 799))
            )
        assert bool(fields) == (mode == "crossed")
        if mode == "shield":
            assert not shift(
                lambda a: tuple(a.read(h, "both") for h in (1118, 1106, 1113, 1119))
            )
    terminal_delta = shift(lambda a: (a.terminal[790], a.terminal[796]))
    reference = (
        {(4, 5): F(1, 8), (4, 6): F(1, 2), (6, 4): F(3, 16), (6, 6): F(3, 16)}
        if archive_guard
        else {
            (4, 5): F(7, 32),
            (4, 6): F(17, 64),
            (4, 2): F(9, 64),
            (6, 4): F(21, 64),
            (6, 6): F(3, 64),
        }
    )
    # Terminal records distinguish the endpoint charges and loads.
    assert sum(reference.values()) == 1
    power = F(1)
    for key, t in terminal_delta.items():
        assert (96 * t).denominator == 1
        power *= reference[key] ** int(-96 * t)
    assert power == (
        4**4
        if archive_guard
        else (F(17, 14) ** 8 if keep else F(17, 14) ** 4 * F(9, 14) ** 3)
    )
    return {
        "terminal_790_796": values(terminal_delta),
        "terminal_H_slope_log_arg_over_96": str(power),
        "terminal_H_slope": log(power) / 96,
        "k7_k11": cut,
        "visible_at": replies,
        "full_field_tv_slope": str(F(sum(map(abs, fields.values()))) / 2),
        "delta_E35_plus4": str(transfer),
        "delta_terminal_45": str(ready),
        "delta_peer_799_single": str(
            inc(lambda a: law.LOADS[a.log[35, 796, 799][0]] == 1)
        ),
        "delta_1118_incoming_peer_single_at_8": str(
            inc(lambda a: law.LOADS[a.log[15, 1106, 1118][0]] == 1)
        ),
        "delta_1106_single_at_9": str(
            inc(lambda a: law.LOADS[a.log[16, 1106, 1107][0]] == 1)
        ),
    }


def run():
    rows, inner, pre, ext, parts = op.archive()
    reg, words, _, digests = op.compare.sharp.replay()
    assert [list(k) for k in inner] == reg["order"]
    assert tuple(op.slot(rows, u, v)[3] for _, u, v in inner) == words[340]
    guards = {
        338: op.entrance(rows, parts[1], (338,)),
        1161: op.entrance(rows, parts[3], (1161,)),
        788: op.entrance(rows, parts[4], (788,)),
    }
    g = F(1, 4) * pre[1, 6]
    for h, b in guards.items():
        g *= b[op.GUARD[h],]
    assert g == F(35, 4096)
    baseline = direct(rows, inner, pre, ext)
    data = list(alternatives(rows, inner, ext, words))
    mass = Counter()
    for row in data:
        mass[row.field] += row.base
    assert mass == {346: F(1, 128), 340: F(3, 512), 390: F(1, 256), 396: F(3, 512)}, (
        mass
    )
    [actual] = [
        r
        for r in data
        if all(
            op.slot(rows, u, v)[1:] == (x, b, f)
            and op.slot(rows, v, u)[1:] == (y, c, -f)
            for (_, u, v), (x, y, b, c, f) in r.log.items()
        )
    ]
    assert actual.field == 340
    sector = law.Sector([(0, 1)], {0: 4, 1: 5}, [0])
    hop = float(abs(sector.evolve(1)[sector.words.index((5, 4))]) ** 2)
    assert abs(sector.hamiltonian[0, 0] - pi / 4) < 1e-12
    return {
        "sha256": digests
        | {
            "lens_archive.json": op.LENS_PIN,
            "homes.json": op.sha256((op.HERE / "homes.json").read_bytes()).hexdigest(),
        },
        "panel_edges": inner,
        "exterior": op.EARLY + op.LATE,
        "outside_pasts": parts,
        "entry_787_1104": values(pre),
        "entry_799": values(ext),
        "other_entries": {str(i): values(x) for i, x in guards.items()},
        "home_count": len(rows),
        "closure_size": len(inner) + len(op.LATE) + sum(map(len, parts)),
        "archived": [actual.field, actual.pivot, actual.ingress, actual.stays],
        "condition": str(g),
        "condition_double799": str(g * ext[6,]),
        "base": {str(k): str(v) for k, v in mass.items()},
        **baseline,
        "exchange_45": {
            "conditional": hop,
            "entropy_slope": log(1.5) / 12,
            "exchange_slope": pi / 48,
            "delta_count": hop * float(STEP) / 12,
            "double799_delta_count": hop * float(STEP) / 24,
            "double799_exchange_slope": pi / 96,
        },
        "trials": [
            [a.field, a.pivot, a.ingress, a.stays, str(a.base), a.log[35, 796, 799]]
            for a in data
        ],
        "selected": {mode: study(data, mode, True) for mode in MODES},
        "unfiltered": {mode: study(data, mode, False) for mode in MODES},
        "double_at_799": {mode: study(data, mode, False, True) for mode in MODES},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    doc = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = op.HERE / "response.json"
    if args.write:
        path.write_text(doc)
    else:
        assert path.read_text() == doc
    print(result["archived"], result["selected"])
