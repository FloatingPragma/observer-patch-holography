"""Transfer one measured arm to the Level 202 charge, load and sign stops."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...rest_reference import energy_index
from ...slice202.long import COLUMNS, STOPS
from . import catalogue, single_end as end

ROOT = Path(__file__).parent
FILES = ("single_end.json", "../../slice202/long_13952.json",
         "../../rest_reference/energy_index.json", "../../rest_reference/energy_index.bin")


def scale(matched):
    inner, outer = map(end.line, matched)
    index = end.infer(inner, outer)
    # Zero initial outward reading on the measured right link. A +3
    # write changes its quadratic price by 9 times the coefficient.
    return end.iv.mpf(index["gain"]), 2*end.iv.mpf(index["slope"])/9


def forecast(charge, birth, gate, first, gain, coefficient):
    """Use only the sharp preparation, two measured scales and supplied order."""
    words = catalogue.WORDS
    lower = np.array([[s == "L" for s in w] for w in words], dtype=float)
    ah = birth-3*int(charge == 0)
    shifts = np.array([0, 6*ah+9, 6*gate+9])
    prices = np.diag((lower @ shifts)*coefficient)
    basis = np.eye(6)
    turns = []
    for j in (1, 2):
        # The second permutation supplies the A-B terminal sign in both orders.
        perm = []
        for w in words:
            z = list(w)
            z[0], z[j] = z[j], z[0]
            perm.append(words.index("".join(z)))
        turns.append(expm(-1j*(prices+gain*(basis-basis[perm]))))
    if not first:
        turns.reverse()
    u, v = turns
    start = basis[words.index("LUV" if charge == -3 else "ULV")]
    occupied = np.array([w[2] != "V" for w in words])
    result = []
    for count in STOPS:
        n, tail = divmod(count, 2)
        wave = np.linalg.matrix_power(v @ u, n) @ start
        marked = np.linalg.matrix_power(abs(v)**2 @ (abs(u)**2), n) @ start
        if tail:
            wave, marked = u @ wave, abs(u)**2 @ marked
        prob = abs(wave)**2
        odd = np.sum(abs(wave-wave[perm])**2)/4
        result.append([*(prob @ lower), prob @ occupied, odd,
                       marked @ lower[:, 2], marked @ occupied, marked.sum()/2])
    return np.array(result)


def read(mounted=False):
    raw = [(ROOT / path).read_bytes() for path in FILES]
    raw[0] = raw[0].replace(b"\r\n", b"\n")
    inputs = dict(zip(FILES, [sha256(b).hexdigest() for b in raw], strict=True))
    local, remote = map(json.loads, raw[:2])
    assert local["manifest_sha256"] == end.gap.m.step.PIN
    assert remote["manifest_sha256"] == energy_index.PIN
    assert remote["columns"] == list(COLUMNS) and remote["stops"] == list(STOPS)
    if mounted:
        assert sha256((catalogue.guide.MOUNT / "manifest.json").read_bytes()).hexdigest() == energy_index.PIN
    panel, = [p for p in local["panels"] if p["field"] == 0]
    gain, coeff = scale(panel["ends"]["receiver"]["matched"])
    # Full interval diameters exceed the respective midpoint errors.
    step = 2*float(gain.delta)+9*float(coeff.delta)
    radii = np.ceil((2*step*np.array(STOPS)+2e-8)*1e10)/1e10
    roster = energy_index.Catalogue()
    results = {}
    for group, issuers in roster.releases.items():
        for key in roster.groups[group]["panels"]:
            assert key not in results
            setup = remote["panels"][key]
            assert setup["charge_A"] in (0, -3)
            assert setup["write_AH"]-3*int(setup["charge_A"] == 0) in (0, -3)
            assert setup["gate_reference"] in (-1, 0)
            args = (setup["charge_A"], setup["write_AH"], setup["gate_reference"],
                    setup["birth_first"], float(gain.mid))
            y = forecast(*args, float(coeff.mid))
            alt = forecast(*args, -float(coeff.mid))
            assert np.max(abs(y[:, :4]-alt[:, :4])) < 2e-10
            assert np.max(abs(y[:, 5:]-alt[:, 5:])) < 2e-10
            assert np.max(abs(1-y[:, 4]-alt[:, 4])) < 2e-10
            checked = np.array(setup["stops"])
            errors = np.max(abs(y-checked), axis=1)
            assert np.all(errors < radii)
            missed = abs(alt[:, 4]-checked[:, 4])-radii
            assert missed.max() > .15
            results[key] = dict(group=group, issuers=len(issuers),
                                max_errors=errors.round(8).tolist(),
                                sign_stop=STOPS[int(missed.argmax())],
                                sign_margin=round(float(missed.max()), 7))
    assert set(results) == set(remote["panels"])
    return dict(inputs=inputs, calibration_manifest=local["manifest_sha256"],
                manifest_sha256=energy_index.PIN, seed=remote["seed"],
                gain=end.bounds(gain), coefficient=end.bounds(coeff),
                issuers=sum(map(len, roster.releases.values())), panels=results,
                stops=list(STOPS), columns=list(COLUMNS), radius=radii.tolist(),
                electron_rest_energy=None)


if __name__ == "__main__":
    end.gap.cli(read, __file__)
