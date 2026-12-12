"""Static two-colour scattering from complete booked exchange records."""

import argparse
import hashlib
import json
from pathlib import Path
from subprocess import check_output

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RR = HERE.parents[1]
N = 10
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
ENROLMENT = RR / "row_02/charged_recoil_grating/closed-enrollment.json"
BACKGROUND = RR / "row_13/colour_trimer/readings.json"
R = sp.Rational
I = sp.eye(N - 1)
C = I[:, 0] + I[:, -1]
CONTACT = C * C.T / 2


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(archive=None):
    require(
        digest(ENROLMENT)
        == "ceadc65ccf5ecddb10b0c4d74b8270d875116f25f8c075df2a576d2b36b5467e",
        "unrecognized enrollment",
    )
    sheet = json.loads(ENROLMENT.read_text())
    if archive:
        from ...row_02.charged_recoil_grating import closed_rims

        require(digest(archive / "manifest.json") == MANIFEST, "wrong archive")
        require(closed_rims.enroll(archive) == sheet, "gateway or receipt mismatch")
    trimer = json.loads(BACKGROUND.read_text())
    require(
        sheet["manifest_sha256"] == trimer["manifest_sha256"] == MANIFEST,
        "different releases",
    )
    gates = sheet["oriented_gates_owner_peer_slots_rank_receipts_flux"]
    ring = trimer["observer_ring"]
    require(
        len(set(ring)) == N
        and [r[:2] for r in gates[:N]]
        == [[a, b] for a, b in zip(ring, ring[1:] + ring[:1])],
        "ring disagreement",
    )
    edges = sorted(set(tuple(sorted(row[:2])) for row in gates))
    return dict(
        ring=ring,
        edges=edges,
        flux=trimer["external_reference_tree_integer_flux"],
        compensation=list(
            zip(
                [g[0] for g in gates[N : 2 * N]],
                [0, 1, 1, -3, -3, -3, -3, 0, 0, 0],
                strict=True,
            )
        ),
    )


def kernels(events, pairs):
    """Rows are initial records. Columns are terminal records."""
    size = N - int(pairs)
    ordinary = sp.zeros(size)
    correlated = sp.zeros(size)

    def index(word):
        return (word[1] - word[0]) % N - 1 if pairs else word[0]

    records = set()
    per_launch = {}
    for start, bond, idle, change, double in events:
        i = index(start)
        require(0 <= i < size and start == idle, "unreadable origin or withhold")
        records.add((tuple(start), bond))
        row = per_launch.setdefault(tuple(start), np.zeros((2, size), dtype=int))
        row[0, i] += 1
        row[0, index(change)] += 1
        row[1, i] += 3
        row[1, index(double)] += 1
    require(
        len(records) == len(events) == size * N * (N if pairs else 1),
        "incomplete records",
    )
    for word, (a, b) in per_launch.items():
        i = index(word)
        if ordinary[i, :] != sp.zeros(1, size):
            require(
                ordinary[i, :] == sp.Matrix([a]) and correlated[i, :] == sp.Matrix([b]),
                "origin-sensitive response",
            )
        ordinary[i, :] = sp.Matrix([a])
        correlated[i, :] = sp.Matrix([b])
    return ordinary / (2 * N), correlated / (4 * N)


def isolated(single):
    # One isolated tag moves left or right in 1/(2N) of the trials each.
    # Merge the two disjoint move menus, assign residual probability to idle.
    step = single - sp.eye(N)
    free = I.copy()
    for r in range(1, N):
        for j in range(N):
            for s in [(r + j) % N, (r - j) % N]:
                if s:
                    free[r - 1, s - 1] += step[0, j]
    return free


def terminal(K, mu):
    p = mu / (N + mu)
    table = p * (I - (1 - p) * K).inv()
    require(
        min(table) >= 0 and all(sum(table[i, :]) <= 1 for i in range(N - 1)),
        "invalid stopped probability",
    )
    return table / mu


def vertex(G, B):
    a = (C.T * B * C)[0] / 2
    y = (C.T * G * C)[0] / 2
    return a, y, (y - a) / a**2, 1 / a - 1 / y


def forecast(B, strength):
    return B + strength * B * CONTACT * B


def band_test(G, B):
    """Compare a fixed-scale projected response with the independently calibrated basis."""

    def array(x):
        return np.array(x.tolist(), dtype=float)

    x = np.arange(1, N)
    modes = np.arange(1, N, 2)
    wave = np.sqrt(2 / N) * np.sin(np.pi / N * np.outer(x, modes))
    fn = array(C).ravel() / np.sqrt(2)
    b, g = array(B), array(G)
    strength0 = float(vertex(G, B)[3])
    results = []
    for m, mode in enumerate(modes, start=1):
        w = wave[:, :m]
        v = w.T @ fn
        bsub, gsub = w.T @ b @ w, w.T @ g @ w
        delta = np.linalg.inv(bsub) - np.linalg.inv(gsub)
        strength = float(v @ delta @ v / (v @ v) ** 2)
        if m == 1:
            coarse = strength
            a_first = float(v @ bsub @ v)
        hidden = fn @ b @ fn - v @ bsub @ v
        expected = 1 / (1 / coarse + v @ bsub @ v - a_first)
        require(
            abs(expected - strength0 / (1 - strength0 * hidden)) < 1e-10,
            "omitted modes",
        )
        require(
            np.max(np.abs(delta - strength * np.outer(v, v))) < 1e-10
            and abs(strength - expected) < 1e-10,
            "wrong projected coupling",
        )
        results.append(dict(mode=int(mode), coupling=round(strength, 10)))

    # Apply both coefficients to the same fine, symmetric contact detector.
    def predict(value):
        pred = np.linalg.inv(np.linalg.inv(bsub) - value * np.outer(v, v))
        return float(v @ pred @ v)

    actual = float(v @ gsub @ v)
    require(
        abs(actual - predict(coarse)) > 1e-10
        and abs(actual - predict(expected)) < 1e-10,
        "cutoff test did not separate rivals",
    )
    return dict(
        bands=results,
        fine_response=round(actual, 10),
        coarse_unchanged=round(predict(coarse), 10),
        transferred=round(predict(expected), 10),
    )


def rational_table(M):
    return [[str(x) for x in row] for row in M.tolist()]


def study(rows):
    one, altered_one = kernels(rows["red"], False)
    require(
        one == altered_one and kernels(rows["green"], False) == (one, one),
        "unmatched one-body controls",
    )
    require(
        one
        == sp.Matrix(
            N,
            N,
            lambda i, j: R(9, 10)
            if i == j
            else R(1, 20)
            if (i - j) % N in (1, N - 1)
            else 0,
        ),
        "one-body calibration",
    )
    K, alternate = kernels(rows["both"], True)
    blank = isolated(one)
    require(N * (K - blank) == CONTACT, "contact support or strength")
    require(
        K == K.T and K * sp.ones(N - 1, 1) == sp.ones(N - 1, 1), "incomplete kernel"
    )
    # A failed attempted hop on a covered site reflects to the initial word.
    reflecting = blank + sp.diag(
        1 - sum(blank[0, :]), *([0] * (N - 3)), 1 - sum(blank[-1, :])
    )
    calibration = terminal(K, R(1)), terminal(blank, R(1))
    _, _, constant, strength = vertex(*calibration)
    settings = []
    for mu in (R(1, 16), R(1, 4), R(1, 2), R(1), R(2), R(4), R(16)):
        G, B = terminal(K, mu), terminal(blank, mu)
        a, y, t, bare = vertex(G, B)
        target = strength / (1 - strength * a)
        require(
            target == t and bare == strength and forecast(B, target) == G,
            "missed a receiver",
        )
        require((G - B) * (I[:, 0] - I[:, -1]) == sp.zeros(N - 1, 1), "odd excess")
        require(vertex(B, B)[2] == 0, "propagation alone reads as scattering")
        plant = terminal((K + blank) / 2, mu)
        require(vertex(plant, B)[3] == R(1, 2), "half-contact unresolved")
        reflected = terminal(reflecting, mu)
        require(
            (reflected - G) * (I + sp.eye(N - 1)[::-1, :]) == sp.zeros(N - 1),
            "reflecting model misses even response",
        )
        require(
            (reflected - G) * (I[:, 0] - I[:, -1]) != sp.zeros(N - 1, 1),
            "missed signed order",
        )
        alt = terminal(alternate, mu)
        alt_t = vertex(alt, B)[2]
        require(alt != forecast(B, alt_t), "matched single-body alternative fits")

        # Start at r=1. Read both orders at separation three at the stop.
        def at_three(X):
            return mu * (X[0, 2] + X[0, -3])

        if mu in (2, 4):
            require(
                at_three(G)
                not in (
                    at_three(forecast(B, constant)),
                    at_three(forecast(B, strength)),
                ),
                "held detector tied",
            )
        settings.append(
            dict(
                mu=str(mu),
                reference=str(a),
                response=str(y),
                T=str(t),
                inferred_contact=str(bare),
                at_three=str(at_three(G)),
                frozen_T=str(at_three(forecast(B, constant))),
                one_visit=str(at_three(forecast(B, strength))),
                reflecting_reverse=str(mu * reflected[0, -1]),
                alternate_T=str(alt_t),
                alternate_residual_rank=(alt - forecast(B, alt_t)).rank(),
                terminal_from_one=[str(x) for x in mu * G[0, :]],
                reference_lost_from_one=str(1 - sum(mu * B[0, :])),
            )
        )
    require(
        all(R(a["T"]) > R(b["T"]) for a, b in zip(settings, settings[1:])),
        "no decreasing interaction",
    )
    return dict(
        one_red=rational_table(one),
        joint=rational_table(K),
        independent=rational_table(blank),
        two_bonds=rational_table(alternate),
        scales=settings,
        spatial=band_test(*calibration),
    )


def make(ldc, archive):
    data = source(archive)
    raw = check_output(
        ["node", HERE / "contacts.mjs", ldc], input=json.dumps(data).encode()
    )
    rows = json.loads(raw)
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=MANIFEST,
        ring=data["ring"],
        collider="c8c80afcab1a87d49903cde87551c23c98fd5aa2",
        kernel_calls=rows["calls"],
        raw_sha256=hashlib.sha256(raw).hexdigest(),
        inputs={
            p.name: digest(p)
            for p in [
                HERE / "DESIGN.md",
                HERE / "contacts.mjs",
                HERE / "measure.py",
                ENROLMENT,
                BACKGROUND,
            ]
        },
        **study(rows),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc", type=Path, default=HERE.parents[6] / "large-defect-collider"
    )
    parser.add_argument("--archive", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--verify", action="store_true")
    group.add_argument("--record", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(make(args.ldc, args.archive), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(encoded)
    else:
        require(path.read_text() == encoded, "replay differs")
    print("Checked all seven scales, five cutoffs and all nine displacement bins.")
