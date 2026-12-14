"""An exchange-sign clock across a stationary neutral background on Level 202."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re

import numpy as np
from scipy.linalg import null_space

from ....dynamics import PHASE_DENOMINATOR, RATE
from ....runner import check
from . import displacement_scan as scan, level_202 as guide

WIDTH = 16384
LONG = 262144
MIDDLE = 2048
REPEATS = 16
STOPS = (1, 2, 3, 5, 8)
CENTRES = {-1: .00073, -2: .00073, 0: .00652, -3: .00652}
SIDE = {1: (.24637, -1.15929), 3: (.24468, -1.16017)}
LOW = {1: (-.21612311, .21569, .31338), 3: (-.21870337, .21480, .31330)}


def pairs(across=False):
    """Neutral positions are in arm order. The donor holds the displaced entry."""
    words = list(combinations(range(8), 4))
    raising = np.array([[set(x) < set(y) for x in words]
                        for y in combinations(range(8), 5)], float)
    basis = null_space(raising)
    assert basis.shape == (70, 14)
    groups = [(k, k+4) for k in range(4)] if across else [(k, k+1) for k in range(0, 8, 2)]
    start = np.array([(-1)**sum(a in x for a, _ in groups)/4
                      if all((a in x) != (b in x) for a, b in groups) else 0 for x in words])
    dimer = basis.T @ start
    assert np.linalg.norm(start-basis@dimer) < 1e-12
    swaps = []
    for j in range(7):
        order = [words.index(tuple(sorted(2*j+1-i if j <= i <= j+1 else i for i in x)))
                 for x in words]
        p = basis.T @ basis[order]
        assert np.linalg.norm(basis[order]-basis@p) < 1e-12
        swaps.append(p)
    return dimer, swaps


def releases(fields, layers, rate, across=False):
    """Packed and transferred turns with the same exterior and two visits per sweep."""
    dimer, swaps = pairs(across)
    # Charge moved from path position 1 to 2+x. Include the price of their join.
    prices = np.cumsum([((e+3)**2-e**2)/PHASE_DENOMINATOR for e in fields[1:9]])
    neutral, charged = [], []
    for group in layers:
        h = np.zeros((14, 14))
        k = np.kron(np.diag(prices), np.eye(14))
        for link in group:
            j = link-2
            perm = np.arange(8)
            perm[j:j+2] = [j+1, j]
            h += rate*(np.eye(14)-swaps[j])
            k += rate*(np.eye(112)-np.kron(np.eye(8)[perm], swaps[j]))
        neutral.append(h)
        charged.append(k)
    return dimer, swaps, prices, scan.spectrum(neutral), scan.spectrum(charged)


def filter_factor(angle, width=WIDTH):
    """Average over a sum of independent, integer delays without choosing eigenvectors."""
    x = np.angle(np.exp(1j*angle))/(2*np.pi)
    z = np.exp(-1j*np.pi*(width-1)*x)*np.sinc(width*x)/np.sinc(x)
    return z**REPEATS


def rates(z):
    """Resolve the zero sign score by a fair coin. Keep both quadratures."""
    return [round(float((1+x)/2), 11) for x in (z.real, z.imag)]


def readers(swaps, site):
    """Test the donor against the paired, inward and central neutral positions."""
    inward = site+1 if site < 4 else site-1
    centre = 4 if site < 4 else 3
    for target in (site ^ 1, inward, centre):
        a, b = sorted((site, target))
        order = np.eye(14)
        for link in (*range(a, b), *range(b-2, a-1, -1)):
            order = swaps[link]@order
        yield (np.eye(14)-order)/2


def delay_banks(setup, tune, width):
    """The two independent delay banks act on the two sides of the inserted questions."""
    dimer, _, _, (wn, n, _, _), (wc, c, _, _) = setup
    link = c[:14].conj().T @ n
    window = filter_factor(wc[:, None]-wn-tune, width)
    # Columns label the stationary components of the untransferred return.
    left = c @ (link*window.conj()*(n.conj().T @ dimer))
    right = c @ ((c[:14].conj().T @ dimer)[:, None]*window)
    return left, right


def measure(setup, tune, offsets, width):
    _, swaps, prices, (wn, *_), (wc, c, _, u) = setup
    left, right = delay_banks(setup, tune, width)
    cell = np.arange(112)//28
    data = []
    for t in (0, *STOPS):
        # The packed copy also evolves between the two banks.
        bra = (left*np.exp(-1j*wn*t)).conj()
        step = np.linalg.matrix_power(u, t)
        base = np.sum(bra*(step@right))
        v = step @ (right if not t else (2*cell[:, None]/3-1)*right)
        arms = []
        for j in range(8):
            row = slice(14*j, 14*(j+1))
            signal = np.sum(bra[row]*v[row])
            odds = [rates(np.sum(bra[row]*(detector@v[row]))/2)
                    for detector in readers(swaps, j)]
            arms.append([rates(signal), *odds])
        data.append(dict(stop=t, blank=rates(base), sites=arms))
    # A finite pulse and its reverse enclose a third independent delay.
    kick = np.exp(.1j*cell)[:, None]
    product = (c.conj().T@(kick*left)).conj()*(c.conj().T@(kick*right))
    beats = wc[:, None]-wn
    transitions = []
    for delta in offsets:
        terms = product*filter_factor(beats-tune-delta, MIDDLE)
        transitions.append([rates(np.sum(terms*np.exp(-1j*t*beats))) for t in (0, 1)])
    return dict(wait=[rates(np.exp(-1j*e)) for e in prices[:2]],
                stops=data, transitions=transitions)


def score(p):
    x = np.asarray(p)
    if x.shape != (2,) or not np.all((0 <= x) & (x <= 1)):
        raise ValueError("Invalid pair of sign probabilities")
    return (2*x-1) @ np.array([1, 1j])


def decode(record):
    """Use sign probabilities alone. No eigenvalue or predicted response enters."""
    waits = [score(rate) for rate in record["wait"]]
    if len(waits) != 2 or any(abs(z-1) > .1 for z in waits):
        raise ValueError("Off the sharp wait branch")
    data = record["stops"]
    if [v["stop"] for v in data] != [0, *STOPS]:
        raise ValueError("Missing stop")
    z = np.array([score(v["blank"]) for v in data])
    if min(abs(z)) < .019 or max(abs(abs(z)-abs(z[0]))) > 2e-8:
        raise ValueError("No isolated beat")
    raw = -np.angle(z[1]/z[0])
    if max(abs(z/z[0]-np.exp(-1j*raw*np.array([0, *STOPS])))) > 2e-6:
        raise ValueError("Inconsistent phase advance")
    clock = raw/2+sum(np.angle(waits))/2
    x = np.arange(8)//2
    response = []
    for v, scale in zip(data, z, strict=True):
        if len(v["sites"]) != 8:
            raise ValueError("Missing receiver")
        table = np.array([[score(p), *(2*score(q) for q in (a, b, c))]
                          for p, a, b, c in v["sites"]])/scale
        if not v["stop"]:
            charge, joint = table.real[:, 0], table.real[:, 1:]
            if (max(abs(table.imag.ravel())) > 6e-7 or abs(sum(charge)-1) > 4e-6
                    or min(charge) < .04 or joint.min() < 0 or (joint-charge[:, None]).max() > 0):
                raise ValueError("Invalid joint comparison")
            readings = dict(charge=charge.round(8).tolist(), joint=joint.round(8).tolist(),
                            odd=joint.sum(axis=0).round(8).tolist())
        else:
            # G = 2 X/3 - 1. Slope for exp(i k X) is -3 Im <Y(t) G>.
            slope = -3*table.imag
            frozen = (slope[4:, 0]/charge[4:])@joint[4:]
            response.append(dict(stop=v["stop"], shift=(x@slope).round(8).tolist(),
                                 half=slope[4:].sum(axis=0).round(8).tolist(),
                                 fixed_label=frozen.round(8).tolist()))
    changes = []
    for p, q in record["transitions"]:
        first, second = score(p), score(q)
        if min(abs(first), abs(second)) < .00002 or abs(abs(first)-abs(second)) > 2e-8:
            raise ValueError("No resolved pulse transition")
        changes.append(dict(weight=round(float(abs(first/z[0])), 9),
                            phase=round(float(-np.angle(second/first*np.exp(1j*raw))), 6)))
    if len(changes) != 2:
        raise ValueError("Missing pulse comparison")
    return dict(clock=round(float(clock), 10), **readings, response=response, pulses=changes)


def identify(setup, tune, offsets, width):
    """Certify the filter window. Independently compare every stationary pair."""
    _, swaps, prices, (wn, n, dn, _), (wc, c, dc, _) = setup
    dist = abs(np.exp(1j*(wc[:, None]-wn-tune))-1)
    i, j = np.unravel_index(dist.argmin(), dist.shape)
    if width == LONG and (i != dc.argmin() or j != dn.argmin()
                          or np.sort(dc)[1]-dc[i] < .1 or np.sort(dn)[1]-dn[j] < .4):
        raise ValueError("Wrong lowest pair")
    radius, gap = (1e-8, .000073) if width == LONG else (.000005, .00086)
    if dist[i, j] > radius or np.partition(dist.ravel(), 1)[1] < gap:
        raise ValueError("Unresolved background or charge")
    state = c[:, i].reshape(8, 14)
    overlaps = state@n[:, j].conj()
    # Coherent replacement of a site in the same stationary background.
    profile = (abs(state)**2).sum(axis=1)
    paired = [[np.linalg.norm(p@row)**2 for p in readers(swaps, k)]
              for k, row in enumerate(state)]
    background = [np.linalg.norm((np.eye(14)-s)@n[:, j])**2/4 for s in swaps[::2]]
    changes = []
    for delta in offsets:
        mid = abs(np.exp(1j*(wc-wn[j]-tune-delta))-1)
        k = mid.argmin()
        if mid[k] >= .000011 or np.partition(mid, 1)[1] < .008:
            raise ValueError("Overlapping pulse lines")
        kick = np.exp(.1j*(np.arange(112)//28))
        changes.append(dict(weight=round(float(abs(np.vdot(c[:, k], kick*c[:, i]))**2), 9),
                            phase=round(float(np.angle(np.exp(1j*(wc[k]-wc[i])))), 9),
                            incident=round(float(dc[k]-dc[i]), 9)))
    return dict(angle=round(float(np.angle(np.exp(1j*(wc[i]-wn[j])))), 10),
                incident=round(float(dc[i]-dn[j]-np.mean(prices)), 10),
                overlap=round(float(np.linalg.norm(overlaps)**2), 9),
                neutral=np.round(background, 9).tolist(),
                charge=profile.round(9).tolist(), joint=np.round(paired, 9).tolist(),
                pulses=changes)


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    data = Path(guide.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    assert all(receipt[key] == value for key, value in chart.items())
    sectors = scan.blocks()
    panels, surveys = [], []
    for row in receipt["panels"]:
        if row["flat"]:
            continue
        f = row["field"]
        assert row["fields"][:9] == [f if j % 2 == 0 else -3-f for j in range(9)]
        key = abs(2*f+3)
        surveys.append(scan.survey(sectors, f))
        for width in (WIDTH, LONG):
            across = width == LONG
            centre, *offsets = LOW[key] if across else (CENTRES[f], *SIDE[key])
            tune = centre-(2*f+3)/36
            setup = releases(row["fields"], chart["layers"], RATE, across)
            records = measure(setup, tune, offsets, width)
            proof = identify(setup, tune, offsets, width)
            result = decode(records)
            rival = releases(row["fields"], chart["layers"], RATE/2, across)
            changed = measure(rival, tune, offsets, width)["stops"][0]["blank"]
            panels.append(dict(field=f, width=width, tune=tune, offsets=offsets,
                               records=records, reading=result, stationary=proof,
                               half_exchange=changed))
    return dict(manifest_sha256=chart["manifest_sha256"], setup_sha256=sha256(data).hexdigest(),
                donor=guide.PATH[1], arm=list(guide.PATH[2:]),
                middle=MIDDLE, repeats=REPEATS, surveys=surveys,
                panels=panels, electron_rest_energy=None)


def verify(actual, stored):
    """Replay the recorded decoder exactly. Long-delay probabilities have their own error."""
    for data in (actual, stored):
        for panel in data["panels"]:
            check(decode(panel["records"]), panel["reading"])
    check({**actual, "panels": []}, {**stored, "panels": []})
    for a, b in zip(actual["panels"], stored["panels"], strict=True):
        check({**a, "records": None, "reading": None}, {**b, "records": None, "reading": None})
        x, y = a["records"], b["records"]
        check({**x, "stops": [], "transitions": []}, {**y, "stops": [], "transitions": []})
        np.testing.assert_allclose(x["transitions"], y["transitions"], atol=1e-9, rtol=0)
        for u, v in zip(x["stops"], y["stops"], strict=True):
            check({**u, "blank": [], "sites": []}, {**v, "blank": [], "sites": []})
            for key in ("blank", "sites"):
                np.testing.assert_allclose(u[key], v[key], atol=1e-9, rtol=0)


def serialize(record):
    """Keep the quadratures for one receiver together on one line."""
    data = json.dumps(record, indent=2, allow_nan=False)
    vector = r"\[[\d.e+,\s-]+\]"
    row = rf"\[(?:\s*{vector},?)+\s*\]"
    return re.sub(f"{row}|{vector}", lambda m: json.dumps(json.loads(m[0])), data)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    actual = read(args.mounted)
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(serialize(actual), encoding="utf-8")
    verify(actual, json.loads(out.read_text(encoding="utf-8")))
    print(out.name, "verified")
