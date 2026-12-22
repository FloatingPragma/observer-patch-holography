"""Native passive cut, phase-sensitive two-reader instruments, and synchronized self-SWAPs."""

import argparse
import json
import math
import numpy as np
from native import (
    AXES,
    C_VALUES,
    EDGES,
    HERE,
    POL,
    clock,
    detection,
    entropy,
    law,
    protocol,
    rho,
    tr_distance,
)

N = 2**22


def projected(cut):
    s = np.array(cut, complex)
    for k in (0, 1):
        for column in (0, 1):
            if k != column:
                s[2 * k : 2 * k + 2, 2 * column : 2 * column + 2] = 0
    return s


def tomography(rng, R):
    rows = []
    for a in AXES:
        for b in AXES:
            probs = [
                np.trace(
                    R @ np.kron((np.eye(2) + h * a) / 2, (np.eye(2) + k * b) / 2)
                ).real
                for h in (1, -1)
                for k in (1, -1)
            ]
            rows.append(detection(rng, probs, N))
    return rows


def swaps(rng, R):
    pol = float(sum(POL**2))
    # Each local swap sign has mean tr(rho_i^2); their product swaps the
    # two whole copies. This experiment uses the same copy pairing at both ends.
    a = b = pol / 2
    joint = float(np.trace(R @ R).real) * pol**2
    prob = [(1 + x * a + y * b + x * y * joint) / 4 for x in (1, -1) for y in (1, -1)]
    counts = detection(rng, prob, N)
    na = counts[0] + counts[1]
    nb = counts[0] + counts[2]
    k = int(rng.hypergeometric(na, N - na, nb))
    return dict(
        counts=counts,
        shuffled=[k, na - k, nb - k, N - na - nb + k],
        local=a,
        model_joint=joint,
    )


def gates():
    def tensor_material(c):
        # (sector, polarization) at each pole, phase-fixing spectator W acts
        # on the first pole. The two polarization spectra are uncorrelated.
        core = rho(c)
        return (
            np.kron(core, np.diag(np.kron(POL, POL)))
            .reshape(2, 2, 3, 3, 2, 2, 3, 3)
            .transpose(0, 2, 1, 3, 4, 6, 5, 7)
            .reshape(36, 36)
        )

    d = tensor_material(0.625) - tensor_material(0.375)
    initial = tr_distance(d)
    assert abs(initial - 0.09375) < 1e-13
    tests = []
    for port in (1, 2):
        for e in EDGES:
            if port not in e:
                continue
            for setting in (0.0, 0.25, math.sqrt(2)):
                branch = 0.0
                for op in law.seam_kraus(e, setting):
                    k = np.kron(op, np.eye(6)) if port == 1 else np.kron(np.eye(6), op)
                    branch += tr_distance(k @ d @ k.conj().T)
                assert branch < 1e-14
                # Erasing the local sector record by summing probabilities
                # and retaining the global coherent unitary are distinct rules.
                W = sum(law.seam_kraus(e, setting))
                u = np.kron(W, np.eye(6)) if port == 1 else np.kron(np.eye(6), W)
                control = tr_distance(u @ d @ u.conj().T)
                assert abs(control - initial) < 1e-12
                tests.append(
                    dict(
                        port=port,
                        edge=e,
                        setting=setting,
                        native_distance=branch,
                        unpinched=control,
                    )
                )
    return dict(initial=initial, tests=tests)


def collect():
    spec = protocol()
    rng = np.random.default_rng(spec["seeds"][0])
    out = []
    for c in C_VALUES:
        R = rho(c)
        deco = projected(R)
        values = np.linalg.eigvalsh(R)
        assert min(values) > 0
        readings = []
        for name, state in (("prior", R), ("booked", deco), ("coherent_control", R)):
            readings.append(
                dict(
                    arm=name,
                    pauli_counts=tomography(rng, state),
                    swaps=swaps(rng, state),
                )
            )
        out.append(
            dict(
                c=c,
                eigenvalues=values.tolist(),
                sector_entropy=entropy(values),
                readings=readings,
                clock=clock(rng, False),
            )
        )
    return dict(
        protocol=spec["sha256"],
        seed=spec["seeds"][0],
        shots=N,
        panels=out,
        gates=gates(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    s = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    dst = HERE / "coherence.json"
    if cli.parse_args().write:
        dst.write_text(s)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(s)
    print(
        "Coherent spectra",
        [(p["c"], p["sector_entropy"]) for p in d["panels"]],
        "distinguishability",
        d["gates"]["initial"],
    )
    k = d["panels"][0]["clock"]
    print(
        "polar, belt, triangle margin", k["polar"], k["belt"], k["face_triangle_margin"]
    )
