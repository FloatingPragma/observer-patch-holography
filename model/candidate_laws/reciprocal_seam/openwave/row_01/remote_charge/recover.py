"""Identify strict transfers from two remote records without specifying their values."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import sympy as sp

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
WINDOW = HERE.parents[1] / "experiments/native_record_provenance/windows.json"
RELEASE = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
INPUT = "231e0e077710e4f8b656e19de754612cbf4fcfab83856d483f621bd0b53491cc"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def pinned(path, expected):
    buf = path.read_bytes()
    require(hashlib.sha256(buf).hexdigest() == expected, path.name)
    return json.loads(buf)


def operators(edges, faces, taps):
    """Use only reciprocal receipts, topology and the registered blank start."""
    ix = {(a, b): i for i, (a, b, *_) in enumerate(edges)}
    require(len(ix) == len(edges), "repeated edge")
    receivers = [ix[tuple(pair)] for pair in taps]
    candidates = []
    for i, (a, b, s, t, left, right) in enumerate(edges):
        require(a < b and 0 <= min(s, t) <= max(s, t) < 3, "orientation")
        require((left >> 4) == (right >> 4) in (0, 1) and
                left & 3 == right >> 2 & 3 and right & 3 == left >> 2 & 3, "peer receipt")
        if left >> 4 == 1:
            require({left & 3, right & 3} == {0, 2}, "unexpected source")
            candidates.append((i, 1 if left & 3 == 0 else -1))
    curl = sp.zeros(len(edges), len(faces))
    for k, face in enumerate(faces):
        require(len(face) == len(set(face)) == 6, "expected complete hexagons")
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            curl[ix[min(a, b), max(a, b)], k] = 1 if a < b else -1
    x = sp.zeros(len(edges), len(candidates))
    blind = []
    for j, (i, sign) in enumerate(candidates):
        x[i, j] = sign
        if not any(curl[i, :]) and i not in receivers:
            blind.append(j)
    # Eliminate the magnetic register. x(t) stores 9**t times the seam impulses.
    lap = curl * curl.T
    previous = None
    panels = []
    for _ in range(13):
        panels.append(x[receivers, :])
        new = (9*x if previous is None else 18*x - 81*previous) - lap*x
        previous, x = x, new
    response = sp.Matrix.vstack(*panels)
    selected = list(response.T.rref()[1])
    visible = [j for j in range(len(candidates)) if j not in blind]
    require(len(selected) == len(visible) == 4 and len(blind) == 2 and
            response[:, blind].is_zero_matrix, "unresolved or extra sources")
    return candidates, visible, selected, response[:, visible]


def decode(response, selected, numerators):
    """Use four readings to predict the entire receiver record."""
    y = sp.Matrix([sp.Rational(v) for v in numerators])
    solution = response[selected, :].inv() * y[selected, :]
    require(response * solution == y, "unused reading contradicts sparse launch")
    return list(solution)


def two_labels(values):
    """The pair is unordered. One observation type cannot establish both charges."""
    distinct = set(values)
    require(len(distinct) <= 2, "more than two response values")
    if len(distinct) == 1:
        return None
    return {"parent": str(sum(distinct)), "one_whole": 0 in distinct}


def transverse(columns, equal=False, marker=False):
    """Idle X or Y coincidence from actual weak singlet amplitudes and overlap tags."""
    buckets = {}
    for left, right, coin, collar, twice_amp, shift in columns:
        require({left, right} == {4, 5}, "missing weak product")
        tag = (coin, collar, 0 if equal else shift, left if marker else None)
        pair = buckets.setdefault(tag, [0, 0])
        pair[left - 4] += twice_amp
    require(sum(a*a + b*b for a, b in buckets.values()) == 4, "norm")
    # X tensor X and Y tensor Y both exchange the two product words.
    return sp.Rational(sum((a+b)**2 for a, b in buckets.values()), 8)


def assay(native):
    meta = pinned(LAW / "runs/manifest.json", RELEASE)
    data = pinned(WINDOW, INPUT)
    require(data["release"] == meta["release"], "release")
    edges = data["field_edges"]
    sources, visible, selected, r = operators(
        [row[:6] for row in edges], data["field_faces"], data["field_receivers"])
    readings = [x for pair in data["r3000_signed_field_numerators"] for x in pair]
    answer = decode(r, selected, readings)
    inferred = two_labels(answer)
    require(inferred and inferred["one_whole"], "no whole and zero pair")
    # Only the audit below consumes the local electric records or the Collider columns.
    local = []
    for i, sign in sources:
        a, b, s, t, _, _, x, y = edges[i]
        require(x + y == 0, "source copies")
        local.append({"vacancy_double_slots": [a, b, s, t] if sign == 1 else [b, a, t, s],
                      "local": sign*x,
                      "inferred": str(answer[visible.index(len(local))]) if len(local) in visible else None})
    require(answer == [local[j]["local"] for j in visible], "local disagreement")
    require(native["traces"]["original"] == list(map(str, readings)), "Collider mismatch")
    controls = {}
    for name, expected in {
        "halves": [sp.Rational(-3, 2)]*4,
        "offset": [a+sp.Rational(3, 2) for a in answer],
        "small": [answer[0], answer[1], sp.Rational(-1, 7), answer[3]],
        "hidden": answer,
        "gradient": answer,
    }.items():
        recovered = decode(r, selected, native["traces"][name])
        require(recovered == expected, name)
        controls[name] = list(map(str, recovered))
    require([(row["a"], row["b"]) for row in native["level1"]] == [(3, 1), (11, 10), (66, 25)]
            and all(row["outcomes"] == [0, -3, 0, -3] for row in native["level1"]), "small sphere")
    for side, columns in enumerate(native["strict_columns"]):
        require({(c[side], c[-1]) for c in columns} == {(4, 0), (5, -3)}, "kernel support")
        require(transverse(columns) == sp.Rational(1, 2) and transverse(columns, True) == 0
                and transverse(columns, True, True) == sp.Rational(1, 2), "idle sign comparison")
    counts = pinned(LAW / "runs/level202-r3000/signed-detector-summary.json",
                    "7c3146d2a161a46232ed1e37c3e68caa32a83ab7a130f6467454d699a5d6dacc")
    require(counts["release"] == data["release"] and counts["seed"] == data["seed"], "idle cohort")
    idle = {axis: [n - opposite, opposite] for axis, (n, _, opposite)
            in counts["formed_idle_equal_axis"].items()}
    require(idle["X"][0] and idle["Y"][0] and not idle["Z"][0], "idle audit")
    matrix = r[selected, :]
    # A common bound on absolute reading error before multiplication by 9**t.
    amp = matrix.inv() * sp.diag(*[9**(i//2) for i in selected])
    return {
        "release": data["release"], "run_sha256": RELEASE,
        "radius_3000_manifest_sha256": data["slice_manifest_sha256"]["3000"],
        "field_manifest_sha256": data["field_manifest_sha256"], "window_sha256": INPUT,
        "seed": data["seed"], "receivers": data["field_receivers"],
        "sources": local, "update_receiver": [list(divmod(i, 2)) for i in selected],
        "numerator_matrix": [list(map(int, row)) for row in matrix.tolist()],
        "selected_numerators": [readings[i] for i in selected],
        "determinant": int(matrix.det()), "unused_checks": len(readings) - len(selected),
        "absolute_error_multipliers": [str(sum(map(abs, row))) for row in amp.tolist()],
        "response": inferred, "controls": controls,
        "idle_corrected_equal_opposite": idle,
        "X_or_Y_equal_probability": {"native": "1/2", "equal_charge": "0", "equal_with_marker": "1/2"},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, help="also rerun the released JS and WebAssembly")
    parser.add_argument("--write", action="store_true", help="create the receipt explicitly")
    opts = parser.parse_args()
    path = HERE / "readings.json"
    if opts.write and opts.collider is None:
        parser.error("--write needs --collider")
    if opts.collider:
        native = json.loads(subprocess.check_output(["node", HERE / "forward.mjs", opts.collider]))
    else:
        native = json.loads(path.read_bytes())["collider"]
    result = assay(native)
    payload = json.dumps(dict(result=result, collider=native), indent=2) + "\n"
    if opts.write:
        path.write_text(payload)
    else:
        require(path.read_text() == payload, "receipt differs")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
