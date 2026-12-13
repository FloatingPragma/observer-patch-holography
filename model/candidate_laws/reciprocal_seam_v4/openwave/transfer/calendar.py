"""A charged path sweep, reduced to two alternating layers with the same duration."""

from functools import partial
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...research.free_records.box import cli
from ..calibration.invariant import align
from ..row_13 import escape


def schedule(layers, n):
    """Return the centres of the visits, their targets and the height prefix."""
    if sorted(k for layer in layers for k in layer) != list(range(n)):
        raise ValueError("Each bond must be active once per sweep")
    a = np.empty(n)
    for t, layer in enumerate(layers):
        for k in layer:
            a[k] = t + 0.5
    if not n or any(np.diff(a) == 0):
        raise ValueError("Require a path and disjoint contacts in each matching")
    prefix, start = align(a)
    if start == 1:
        prefix.append(list(range(1, n, 2)))
    return a, (1 + 2 * (np.arange(n) % 2)) * (len(layers) / 4), prefix


def turn(price, perm, groups=()):
    """One symmetric local T. Equal-colour slots may carry a nontrivial swap."""
    d = (price[perm] - price) / 2
    omega = np.hypot(RATE, d)
    sinc = np.sin(omega) / omega
    stay = np.exp(-1j * (RATE + d)) * (np.cos(omega) + 1j * d * sinc)
    cross = np.exp(-1j * RATE) * (1j * RATE * sinc)

    def apply(x, inverse=False):
        y = x[perm]
        for idx, s in groups:
            y[idx] = s @ x[idx]
        a, b = (stay.conj(), cross.conj()) if inverse else (stay, cross)
        return a[:, None, None] * x + b[:, None, None] * y

    return apply


def drift(x, phase):
    return np.exp(-1j * phase)[:, None, None] * x


class Calendar:
    def __init__(self, layers, flux, turns):
        self.turns = turns
        self.length = len(layers)
        self.a, self.b, self.prefix = schedule(layers, len(turns))
        self.price = flux**2 / PHASE_DENOMINATOR
        self.total = self.price.sum(axis=1)
        self.phase = self.price @ (self.a - self.b)

    def transform(self, x, inverse=False, phase=True, prefix=True):
        """Apply W = Q P or its adjoint, optionally omitting a calibration."""
        if phase and not inverse:
            x = drift(x, self.phase)
        if prefix:
            for layer in self.prefix[::-1] if inverse else self.prefix:
                for k in layer:
                    before, after = self.b[k], self.length - self.b[k]
                    if inverse:
                        before, after = -after, -before
                    d = self.price[:, k]
                    x = drift(self.turns[k](drift(x, before * d), inverse), after * d)
        return drift(x, -self.phase) if phase and inverse else x

    def sweep(self, x, length=None):
        step = self.total * ((self.length if length is None else length) / 4)
        for parity in (0, 1):
            x = drift(x, (1 + parity) * step)
            for gate in self.turns[parity::2]:
                x = gate(x)
        return drift(x, step)

    def describe(self):
        return dict(
            counts=self.length,
            native_centres=self.a.tolist(),
            aligned_centres=self.b.tolist(),
            prefix=self.prefix,
            prefix_visits=sum(map(len, self.prefix)),
            phase_links=int(np.count_nonzero(self.a - self.b)),
        )


def from_sector(s, bonds):
    """bonds[i] indexes path bond i in the sector's priority order."""
    flux = np.asarray(s.fluxes)[:, bonds]
    layers = [[bonds.index(k) for k in layer] for layer in s.layers]
    turns = [
        turn(flux[:, i] ** 2 / PHASE_DENOMINATOR, s.swaps[k])
        for i, k in enumerate(bonds)
    ]
    return Calendar(layers, flux, turns)


def small(mounted):
    path = escape.m.route(6, mounted)
    seats = path["holders"]
    gates = list(zip(seats[:-1], seats[1:], strict=True))
    order = sorted(range(5), key=path["priorities"].__getitem__)
    labels = [5, 1, 1, 1, 4, 0]
    fields = np.cumsum(np.array(escape.m.Q)[labels])[:-1]
    sector = Sector(
        [gates[k] for k in order], dict(zip(seats, labels, strict=True)), fields[order]
    )
    assert not any(sector.exterior)
    c = from_sector(sector, [order.index(k) for k in range(5)])
    x = sector.launch()
    x = (x + x[sector.swaps[order.index(0)]]) / np.sqrt(2)
    ix = [sector.owners.index(h) for h in seats]
    lower = np.asarray(sector.words)[:, ix] == 5

    def bank(v):
        return (abs(v.ravel()) ** 2 @ lower).tolist()

    choices = {
        "reduced": c.transform,
        "no_phase": partial(c.transform, phase=False),
        "no_prefix": partial(c.transform, prefix=False),
        "two_counts": c.transform,
    }
    receipts = []
    for periods in (1, 3):
        direct = sector.evolve(c.length * periods, x)
        row = dict(counts=c.length * periods, native=bank(direct))
        for name, analyser in choices.items():
            v = analyser(x[:, None, None])
            for _ in range(periods):
                v = c.sweep(v, 2 if name == "two_counts" else None)
            out = analyser(v, inverse=True)
            if name == "reduced":
                np.testing.assert_allclose(out.ravel(), direct, rtol=0, atol=1e-13)
            row[name] = bank(out)
        receipts.append(row)
    return dict(**path, **c.describe(), labels=labels, stops=receipts)


def signed_calendar(data, layers):
    w, stride, words, cuts = data
    ranks = (w == 1).cumsum(axis=1) - (w == 1)
    colours = escape.m.colour()
    turns = []
    for k in range(11):
        swapped = words + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
        perm = np.searchsorted(words, swapped)
        np.testing.assert_array_equal(words[perm], swapped)
        cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
        groups = [
            (np.flatnonzero(cc & (ranks[:, k] == r)), s) for r, s in enumerate(colours)
        ]
        turns.append(turn(cuts[:, k] ** 2 / PHASE_DENOMINATOR, perm, groups))
    return Calendar(layers, cuts[:, :11], turns)


def ten(mounted, digest):
    raw = Path(escape.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(raw)
    chart = escape.m.route(12, mounted)
    assert parent["manifest"] == digest
    assert all(parent[k] == v for k, v in chart.items())
    data, spaces, ids = escape.m.sector(12)
    x, _, _, floor = escape.setup(data, spaces, ids)
    c = signed_calendar(data, chart["layers"])
    launch = x.reshape(-1, 6)
    support = np.flatnonzero(np.any(launch, axis=1))
    determinant = escape.projection()[1]
    v = c.transform(x)
    rows = []
    for n in range(1, 6):
        v = c.sweep(v)
        if n not in (1, 3, 5):
            continue
        out = c.transform(v, inverse=True)
        a = launch[support].conj().T @ out.reshape(-1, 6)[support]
        b = np.einsum("nak,a->nk", out[floor], determinant)
        prior = next(r for r in parent["release"] if r["count"] == n * c.length)
        for op, key in [(a, "return_block"), (b, "fragment_block")]:
            np.testing.assert_allclose(
                op, escape.decode(prior[key]), atol=2e-13, rtol=0
            )
        rows.append(
            dict(
                counts=n * c.length,
                return_probability=(abs(a) ** 2).sum(0).tolist(),
                fragment_probability=(abs(b) ** 2).sum(0).tolist(),
            )
        )
    return dict(
        **chart, **c.describe(), escape_sha256=sha256(raw).hexdigest(), stops=rows
    )


def read(mounted=False):
    manifest = escape.m.source(mounted)[0]["manifest_sha256"]
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=manifest,
        six=small(mounted),
        ten=ten(mounted, manifest),
    )


if __name__ == "__main__":
    cli(read, __file__)
