"""One registered exchange between two equal free comparisons."""

from pathlib import Path
from hashlib import sha256
import argparse
import json
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from ...row_29.forced_step.forced_step import archive, sphere_chart
from ...row_23.pair_response import measure as native
from ....electric import repair_terms, swap_term

HERE = Path(__file__).resolve().parent
PIN = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
PINS = [
    native.FINGERPRINT,
    "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
]
WAITS = [0, 1, 13, 150, 151, 1024]
UNIT = 10**12


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_operations():
    for left, right, w in [(6, 0, 3), (0, 6, -3)]:
        terms = repair_terms(left, right)
        for coin in [0, 1]:
            sub = [t for t in terms if t.collar[0] == coin]
            assert {t.flux for t in sub} == {0, w}
            for t in sub:
                s = swap_term(t.left, t.right, t.flux)
                assert s.flux + t.flux == w and s.amplitude == 1
                assert any(
                    (s.left, s.right, s.flux) == (q.left, q.right, q.flux)
                    and t.amplitude == -q.amplitude
                    for q in sub
                )
    assert all(
        repair_terms(i, j)[0].flux == 0 for i in range(1, 6) for j in range(1, 6)
    )


def chart(level, mounted=False):
    assert digest(native.RUNS / "manifest.json") == PIN
    d = json.loads((native.RUNS / "manifest.json").read_bytes())
    assert d["release"] == native.RELEASE
    run = next(x for x in d["runs"] if x["level"] == level and x["seed"] == 2026120113)
    path = native.RUNS / run["archive"]
    assert digest(path) == run["archive_sha256"]
    if mounted:
        ref = native.MANIFEST.parents[1] / f"level{level}"
        assert digest(ref / "manifest.json") == PINS[level - 1]
        m = json.loads((ref / "manifest.json").read_bytes())
        assert m["release"] == native.RELEASE and m["seed"] == run["seed"]
        assert (
            m["files"][m["run"] + "/" + path.name]["sha256"]
            == digest(ref / path.name)
            == digest(path)
        )
    graph, back, enrolled = archive(level)
    t = sphere_chart(str(level), "c2", graph, back, enrolled)
    owners = list(t.owners)
    assert len(set(t.seams)) == len(t.seams)
    assert all(a < b for a, b in t.seams)
    with np.load(path, allow_pickle=False) as f:
        rows = f["primary_rows"]
    assert sha256(rows.tobytes()).hexdigest() == run["primary_rows_sha256"]
    strict = {}
    for i, s in zip(*np.where((rows[:, 4:7] >> 4) == 1)):
        j = int(graph[i, s])
        if i > j:
            continue
        b = back[i, s]
        a1, a2 = int(rows[i, 4 + s]), int(rows[j, 4 + b])
        assert {a1, a2} == {18, 24} and a1 != a2
        strict[int(i), j] = 1 if a1 == 18 else -1
    assert len(strict) == run["material_summary"]["strict_all_owners"]
    M = len(t.seams)
    i, j, v = zip(*[(i, j, x) for j, c in enumerate(t.curl) for i, x in c.items() if x])
    c = sparse.csr_matrix((np.asarray(v, float), (i, j)), shape=(M, t.faces))
    area = np.array(t.areas, float)
    assert min(area) >= 5 / 6
    assert set(np.diff(c.indptr)) <= {0, 2} and np.all(c.sum(axis=1) == 0)
    a, b = np.asarray(t.seams).T
    D = sparse.csr_matrix(
        (np.repeat([1.0, -1.0], M), (np.r_[a, b], np.tile(np.arange(M), 2))),
        shape=(len(graph), M),
    )[owners]
    assert (D @ c).nnz == 0 and max(np.diff(D.indptr)) <= 3
    assert t.faces - 1 + len(owners) - 1 == M
    return t, c, area, D, strict, digest(path)


def backgrounds(t, D):
    ground = D[1:].tocsc()
    solver = splu((ground @ ground.T).tocsc())
    x = {v: i for i, v in enumerate(t.owners)}
    fields = []
    for direction in [0, 1]:
        price = []
        for start in range(0, len(t.seams), 64):
            edges = t.seams[start : start + 64]
            y = np.zeros((D.shape[0], len(edges)), order="F")
            for col, edge in enumerate(edges):
                y[x[edge[direction]], col] = -3
                pool = [x[i] for i in t.owners[:5] if i not in edge][:3]
                y[pool, col] = 1
            potentials = solver.solve(y[1:].copy(order="F"))
            e = ground.T @ potentials
            assert np.max(abs(D @ e - y)) < 1e-9
            price.extend(e[start : start + len(edges)].diagonal() * (1 - 2 * direction))
        fields.append(price)
    return np.array(fields).T


def meters(s, L, overlap_a, overlap_b):
    # Two coherent versions, equal total norms. Require no photons off target.
    denom = -np.expm1(L - s).real
    outside = 1 - np.exp(-s) * (
        np.expm1(abs(overlap_a) ** 2)
        + np.expm1(abs(overlap_b) ** 2)
        - 2 * np.expm1(overlap_a.conj() * overlap_b).real
    ) / (2 * denom)
    return outside, np.exp(-s) * abs(overlap_a - overlap_b) ** 2 / (2 * denom)


def counts(d, R, local, e):
    a = d * R
    b = d
    s = np.sum(abs(d) ** 2, axis=1)
    L = np.sum(a.conj() * b, axis=1)
    D = -np.expm1(L - s).real
    assert min(D) > 0
    assert np.max(abs(L.imag - local / 108)) < 2e-12
    F = (a - b) / np.linalg.norm(a - b, axis=1)[:, None]

    def product(x):
        return np.sum(F.conj() * x, axis=1)

    A, B = map(product, [a, b])
    outside, one = meters(s, L, A, B)
    # The splitter gives P(all to left), with no vacuum in the herald.
    left = np.exp(-s) * (np.expm1(s / 2) - np.expm1(L / 2).real) / D
    both = 1 - 2 * left
    lower = 1 - 2 * both - outside
    assert np.all((lower <= one + 1e-11) & (one < 1) & (lower > 0))
    # Withhold the first free update after release. The charge and number
    # still match. Read the packet at the originally agreed appointment.
    lost = meters(s, L, product(a * R.conj()), product(b * R.conj()))[1]
    # Mark the path privately. Blank no longer erases the record.
    marked = np.exp(-s) * (abs(A) ** 2 + abs(B) ** 2) / 2
    # If the exchange is omitted the moved branch is driven in both steps.
    ss = np.sum(abs(a + b) ** 2, axis=1)
    angle = -(18 + 12 * e - local[:, None]) / 108
    omitted = -np.expm1(-ss[:, None] / 2 + 1j * angle).real / 4
    over = np.exp(-ss[:, None]) * ss[:, None] / (8 * omitted)
    return np.column_stack(
        (D / 4, left, both, outside, lower, one, lost, marked, omitted, over)
    )


COLUMNS = [
    "stay",
    "left_only",
    "both",
    "outside",
    "lower",
    "one_in_packet",
    "missed_step",
    "marked",
    "no_swap_stay_forward",
    "no_swap_stay_reverse",
    "no_swap_one_forward",
    "no_swap_one_reverse",
]


def sweep(level, mounted):
    t, c, area, D, strict, sha = chart(level, mounted)
    E = backgrounds(t, D)
    b = c @ sparse.diags(1 / np.sqrt(area))
    val, V = np.linalg.eigh((b.T @ b).toarray())
    assert abs(val[0]) < 1e-10 and val[1] > 0 and val[-1] < 9 + 1e-10
    k = val[1:]
    V = V[:, 1:]
    omega = np.sqrt(k * (1 - k / 36))
    R = 1 - k / 18 - 1j * omega / 3
    local = np.asarray(b.multiply(b).sum(axis=1)).ravel()
    output = np.zeros((len(t.seams), len(COLUMNS)), dtype=np.int64)
    live = np.where(local > 0)[0]
    for start in range(0, len(live), 96):
        ids = live[start : start + 96]
        u = b[ids] @ V
        p = np.sum(u**2 / k, axis=1)
        assert max(p) <= 0.5 + 1e-10
        assert max(abs(np.sum(u**2, axis=1) - local[ids])) < 1e-10
        alpha = 3 * u * (omega - 1j * k / 6) / (k * np.sqrt(36 * omega))
        d = (R - 1) * alpha
        assert np.max(abs(d + 1j * R * u / np.sqrt(36 * omega))) < 2e-13
        # Independent calibration from the sharp real histories in x,p coordinates.
        mom = -u
        pos = mom / 3
        bcal = (omega * pos + 1j * (mom - k * pos / 6)) / np.sqrt(36 * omega)
        mom = mom - k * pos / 3
        pos = pos + mom / 3
        acal = (omega * pos + 1j * (mom - k * pos / 6)) / np.sqrt(36 * omega)
        assert max(np.max(abs(bcal - d)), np.max(abs(acal - R * d))) < 2e-12
        values = counts(d, R, local[ids], E[ids])
        output[ids] = np.rint(UNIT * values).astype(np.int64)
    # A bridge has identical final field arms. Without exchange there is
    # still a potential phase, but the one-quantum probability stays zero.
    dark = np.where(local == 0)[0]
    output[dark, 8:10] = np.rint(
        UNIT * (1 - np.cos((18 + 12 * E[dark]) / 108)) / 4
    ).astype(np.int64)
    rows = [
        [int(a), int(b), strict.get((a, b), 0), *r]
        for (a, b), r in zip(t.seams, output.tolist(), strict=True)
    ]
    return dict(
        level=level,
        manifest_sha256=PINS[level - 1],
        archive_sha256=sha,
        owners=len(t.owners),
        faces=t.faces,
        strict=len(strict),
        outside=[list(x) for x in sorted(set(strict) - set(t.seams))],
        bridges=len(dark),
        rows=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    check_operations()
    out = dict(
        release=native.RELEASE,
        register_sha256=PIN,
        design_sha256=digest(HERE / "DESIGN.md"),
        unit=UNIT,
        waits=WAITS,
        columns=["owner", "peer", "strict_orientation", *COLUMNS],
        charts=[],
    )
    for level in range(1, 5):
        x = sweep(level, args.mounted)
        out["charts"].append(x)
        print(level, x["strict"], len(x["rows"]), x["bridges"], flush=True)
    dest = HERE / "trials.json"
    if args.write:
        dest.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    prev = json.loads(dest.read_bytes())
    for a, b in zip(prev["charts"], out["charts"], strict=True):
        x, y = np.asarray(a.pop("rows")), np.asarray(b.pop("rows"))
        assert np.array_equal(x[:, :3], y[:, :3]) and np.max(abs(x - y)) <= 5
    assert prev == out
