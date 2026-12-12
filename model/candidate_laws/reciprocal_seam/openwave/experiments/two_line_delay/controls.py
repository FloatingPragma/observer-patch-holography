"""Acquire phase and timing controls from the actual booked circuits."""

from argparse import ArgumentParser
import json
from hashlib import sha256
import subprocess

import numpy as np

from .acquire import HERE, LDC, fringes


def phase(w, u, z, k):
    """Vacuum or circular-noise blank probabilities, idle or displaced source."""
    nu = np.sqrt(w * (1 - w / 36))
    x = 3 * u.T @ z
    p = np.zeros_like(x)

    def coherent():
        return (nu * x + 1j * (p - w * x / 6)) / np.sqrt(36 * nu)

    launch = coherent()
    results = []
    for _ in range(8):
        p -= w * x / 3
        x += p / 3
        flight = coherent()
        row = []
        for noise in (0.0, (1 + k) / 8):
            arms = []
            for toggle in (0, 1):
                # Apply the inverse write to the signal arm only.
                a = toggle * flight
                before = (toggle + 1) * flight
                b = before - launch
                zeta = np.exp(
                    1j * np.vdot(before, -launch).imag
                    + np.vdot(a, b)
                    - (np.vdot(a, a) + np.vdot(b, b)) / 2
                    - noise * np.vdot(b - a, b - a)
                )
                arms.append(
                    [
                        round(float((1 + t) / 2), 14)
                        for t in (zeta.real, -zeta.imag, zeta.imag)
                    ]
                )
            row.append(arms)
        results.append(row)
    return results


def acquire():
    payload = (HERE / "records.json").read_bytes()
    assert (
        sha256(payload).hexdigest()
        == "1d341b14387cd9db415c0ccef0625de42f1374681c049753c280fcaf77f4ffcf"
    )
    m = json.loads(payload)
    result = json.loads(
        subprocess.check_output(["node", str(HERE / "relay.mjs"), str(LDC)])
    )
    C = np.zeros((len(m["edges"]), len(m["faces"])), int)
    for j, f in enumerate(m["faces"]):
        for a, b in zip(f, f[1:] + f[:1]):
            C[m["edges"].index(sorted((a, b))), j] = 1 if a < b else -1
    w, u = np.linalg.eigh(C.T @ C)
    result["probes"] = []
    for k, terms in enumerate(result["circuits"]):
        j = np.zeros(len(C), int)
        for e, v in terms:
            j[e] = v
        # Use the actual net current read after the booked exchanges.
        z = (C.T @ j) // (3 * (6 + k))
        assert np.array_equal(3 * C @ z, j) and np.array_equal(C.T @ j, 3 * (6 + k) * z)
        result["probes"].append(
            dict(blanks=phase(w, u, z, k), changed=fringes(w, u, z, k, 2 / 5))
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    result = acquire()
    dest = HERE / "controls.json"
    if parser.parse_args().write:
        with dest.open("x") as f:
            json.dump(result, f, indent=1)
            f.write("\n")
    reference = json.loads(dest.read_bytes())
    for a, b in zip(result.pop("probes"), reference.pop("probes"), strict=True):
        assert set(a) == set(b)
        for key in a:
            np.testing.assert_allclose(a[key], b[key], rtol=0, atol=2e-13)
    assert result == reference
    print(
        "Two circuit lists, eight phase waits, altered step and seven relay schedules agree."
    )
