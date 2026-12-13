"""Predict the Level 202 catalogue's three-holder banks from isolated detectors."""

from hashlib import sha256
from itertools import permutations
import json
from math import cos, pi, sqrt

import numpy as np
from scipy.linalg import expm, schur

from ....research.free_records.box import cli
from ...rest_reference import energy_index
from .. import guide
from .meter import iv, probability

FILES = ("rest_reference/energy_index.json", "rest_reference/energy_index.bin",
         "rest_reference/neutral_order.json", "slice202/long_13952.json",
         "consensus/lapse.json", "consensus/three_way.json")
WORDS = tuple(map("".join, permutations("LUV")))
ARMS = ("sharp", "plus", "minus")


def calibration(pair):
    """Single A-to-leaf crossing and odd probability, with lower at A."""
    p, odd = map(probability, pair)
    if p.a <= 0:
        raise ValueError("No resolved transfer")
    r = (.5-odd)/p
    u = p*(1+r**2)
    if u.b >= 1 or r.a <= 0 <= r.b:
        raise ValueError("Unresolved branch or sign")
    g = iv.atan2(iv.sqrt(u), iv.sqrt(1-u))/iv.sqrt(1+r**2)
    return g, g*r


def forecast(lower_at_a, birth_first, pairs, *, reverse_ah=False):
    """No fields, catalogue energies or late counts enter this function."""
    # The calibration order skips the first AB if the lower starts on H.
    edges = [1, 2] if birth_first else [2, 1]
    measured = pairs[::-1] if not birth_first and not lower_at_a else pairs
    potential = np.zeros(6)
    eye = np.eye(6)
    turns = []
    errors = []
    for j, pair in zip(edges, measured, strict=True):
        rate, half = calibration(pair)
        g, d = float(rate.mid), float(half.mid)
        if max(abs(float(rate.a)-pi/4), abs(float(rate.b)-pi/4)) > .001 or abs(half).b > .05:
            raise ValueError("Outside the certified sweep window")
        if reverse_ah and j == 1:
            d = -d
        potential += np.array([2*d if w[j] == "L" else 0. for w in WORDS])
        perm = []
        for w in WORDS:
            z = list(w)
            z[0], z[j] = z[j], z[0]
            perm.append(WORDS.index("".join(z)))
        turns.append(g*(eye-eye[perm]))
        errors.append((float(rate.delta), float(half.delta)))

    # Full interval diameters overestimate the distance to the midpoint.
    eps = 4*sum(np.max(errors, axis=0)) + 1e-10
    a, b = [expm(-1j*(turn+np.diag(potential))) for turn in turns]
    u = b @ a
    diag, basis = schur(u, output="complex")
    assert np.linalg.norm(diag-np.diag(np.diag(diag))) < 1e-11
    angles = pi/2-np.angle(1j*np.diag(diag))
    assert max(abs(angles-pi/2)) < 1.8
    word = "LUV" if lower_at_a else "ULV"
    sharp = eye[WORDS.index(word)]
    rotated = eye[WORDS.index(word[-1]+word[:-1])]
    columns = (sharp, (sharp+1j*rotated)/sqrt(2), (sharp-1j*rotated)/sqrt(2))
    predictions = {}
    for label, x in zip(ARMS, columns, strict=True):
        excess = np.dot(angles-min(angles), abs(basis.conj().T @ x)**2)
        at_ten = np.linalg.matrix_power(u, 5) @ x
        yes = sum(abs(v)**2 for v, w in zip(at_ten, WORDS, strict=True) if w[0] == "L")
        predictions[label] = dict(excess=float(excess), lower_A_10=float(yes))
    return dict(excess_error=float(2*eps/cos(.9)**2+1e-10),
                probability_error=float(10*eps+1e-10), readings=predictions)


def comparison(trial, observed, arm):
    """Distance to the nearest observed limits, positive inside the intervals."""
    r, bank = trial["readings"][arm], observed["bounded_sweep"][arm]
    lo, hi = bank["excess_interval"]
    delta = abs(bank["observed_fraction"]-r["lower_A_10"])
    energy = min(r["excess"]-lo, hi-r["excess"])
    prob = bank["frequency_radius"]-delta
    return np.array([energy, prob]), np.array([trial["excess_error"], trial["probability_error"]])


def read(mounted=False):
    root = energy_index.HERE.parent
    files = {f: (root / f).read_bytes() for f in FILES}
    hashes = {f: sha256(v).hexdigest() for f, v in files.items()}
    roster = energy_index.Catalogue()
    cal = json.loads(files[FILES[2]])
    sources = json.loads(files[FILES[3]])
    checks = json.loads(files[FILES[5]])
    manifest = energy_index.PIN
    assert all(r["manifest_sha256"] == manifest for r in (cal, sources, checks))
    assert cal["long_sha256"] == checks["inputs"]["long_13952.json"] == hashes[FILES[3]]
    assert checks["inputs"]["lapse.json"] == hashes[FILES[4]]
    if mounted:
        assert sha256((guide.MOUNT / "manifest.json").read_bytes()).hexdigest() == manifest
    passed, rejected, rows = [], [], {}
    for name, entries in roster.releases.items():
        assert len(entries) == roster.groups[name]["count"]
        for key in roster.groups[name]["panels"]:
            panel = sources["panels"][key]
            local = cal["panels"][key]
            assert local["issuers"] == len(entries)
            args = (panel["charge_A"] == -3, panel["birth_first"], local["link_crossing_and_odd"])
            trial = forecast(*args)
            reverse = forecast(*args, reverse_ah=True)
            bank = roster.two_link[name][key]
            for arm in ARMS:
                gap, err = comparison(trial, bank, arm)
                passed.append(gap-err)
                gap, err = comparison(reverse, bank, arm)
                rejected.append(-gap-err)
            rows[key] = dict(group=name, issuers=len(entries), **trial)
    assert len(rows) == 12 and len(passed) == 36
    return dict(release=cal["release"], seed=cal["seed"], manifest_sha256=manifest,
                inputs=hashes, issuers=sum(len(v) for v in roster.releases.values()),
                least_margins_energy_charge=np.min(passed, axis=0).tolist(),
                least_reversed_misses_energy_charge=np.min(rejected, axis=0).tolist(),
                panels=rows, electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
