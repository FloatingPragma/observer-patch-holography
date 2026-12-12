"""Every address, both source flags, and both outputs of a matched copy comparison."""

from itertools import product
from math import factorial, ceil, log
from pathlib import Path
import argparse
import json

import numpy as np

from ..equal_visit import acquire as src
from ..quantum_flight.launch import Field

HERE = Path(__file__).resolve().parent
WAITS = (0, 1, 7, 13, 150, 151, 1024, 262144)
EPS = 1e-6
PREC = 10**14


def output(d, R, n, phase, marked=False):
    # For each ordered pair x,y of private bit strings compute the coherent
    # amplitudes in the two output ports. Relative phases of the amplitudes
    # on the source words cancel with those of the repeated preparation.
    a = d[:, None, :]
    b = d[None, :, :] * np.exp(1j * n * np.angle(R)) * phase
    plus = (a + b) / np.sqrt(2)
    minus = (a - b) / np.sqrt(2)

    def norm(v):
        return (abs(v) ** 2).sum(axis=2)

    def swapped(v):
        return (v.swapaxes(0, 1).conj() * v).sum(axis=2)

    weight = np.exp(-norm(plus) - norm(minus)) / len(d) ** 2
    out = []
    for difference in range(3):
        direct = weight * norm(plus) ** (2 - difference) * norm(minus) ** difference
        cross = (
            weight * swapped(plus) ** (2 - difference) * swapped(minus) ** difference
        )
        if marked:
            cross = np.diag(np.diag(cross))
        coeff = 2 * factorial(difference) * factorial(2 - difference)
        values = [(direct.sum() + sign * cross.sum().real) / coeff for sign in [1, -1]]
        assert min(values) > -1e-14
        out.append([round(float(x) * PREC) for x in values])
    return out


def observe(raw):
    # Input is two unnormalised banks of six probabilities.
    t = np.array(raw) / PREC
    assert t.shape == (2, 3, 2)
    u = t.mean(axis=0) * np.array([1, -1, 1])[:, None]
    return float(u[:, 0].sum() - u[:, 1].sum()), float(u.sum())


def counts(d, R, n, marked=False):
    result = [output(d, R, n, p, marked) for p in [1, 1j]]
    joint, field = observe(result)
    return dict(n=n, raw=result, joint=rd(joint), field=rd(field))


def rd(x):
    return round(float(x), 14)


def run(mounted=False):
    t, c, a, _, strict, sha = src.chart(1, mounted)
    src.check_operations()
    assert strict == {(1, 3): 1, (10, 11): 1, (25, 66): 1}
    f = Field(c.toarray(), a, t.seams, 1)
    contacts = sorted(strict)
    j = [t.seams.index(k) for k in contacts]
    incidence = c.toarray()[j].astype(int)
    assert round(np.linalg.det(incidence @ incidence.T)) > 0
    q = np.array(list(product([0, 1], repeat=len(j))))
    d = 3 * (q @ f.write[:, j].T) * (f.phase - 1)
    power = np.sum(abs(d) ** 2, axis=1)
    lines = (np.exp(-power)[:, None] * abs(d) ** 2).mean(axis=0)
    p = lines.sum()
    records = []
    for n in WAITS:
        reading = counts(d, f.phase, n)
        rotation = np.exp(1j * n * np.angle(f.phase))
        prediction = abs(lines @ rotation) ** 2
        assert abs(reading["joint"] - prediction) < 1e-13
        reading["prediction"] = rd(prediction)
        # Propagate both copies independently for the equal-age comparison.
        equal = counts(d * rotation, f.phase, 0)
        assert abs(equal["joint"] - p**2) < 1e-13
        if n:
            assert abs(equal["field"] - records[0]["field"]) < 1e-13
        reading["matched_raw"] = equal["raw"]
        reading["one"] = rd(
            float(np.mean(np.exp(-power) * np.sum(abs(d * rotation) ** 2, axis=1)))
        )
        reading["matched"] = [equal["joint"], equal["field"]]
        records.append(reading)
    mark = counts(d, f.phase, 0, True)
    one = counts(d[:2], f.phase, 0)
    joint, field = observe(records[0]["raw"])
    assert abs(mark["field"] - field) < 1e-13
    assert mark["joint"] <= field and abs(one["joint"] - one["field"]) < 1e-13
    assert joint - field > 2 * EPS and joint - records[1]["joint"] > 2 * EPS
    # An error allowance per signed observable, including final rounding.
    # Accumulate both settings separately on independent banks.
    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        design_sha256=src.digest(HERE / "DESIGN.md"),
        source_sha256=src.digest(HERE.parent / "capture" / "PROOF.md"),
        contacts=[list(k) for k in contacts],
        gram=(incidence @ incidence.T).tolist(),
        phase=[rd(-np.angle(z)) for z in f.phase],
        unit=PREC,
        one_lines=[round(float(x) * PREC) for x in lines],
        one=rd(p),
        power=[rd(y) for y in power],
        records=records,
        marked=mark,
        single_contact=one,
        sign_error=EPS,
        yield_ratio_lower=rd(
            (min(a["one"] for a in records) - EPS) / (p + EPS) - 1e-10
        ),
        purity_lower=rd(
            (min(a["matched"][0] for a in records) - EPS) / (p + EPS) ** 2 - 1e-9
        ),
        entanglement_lower=rd(joint - field - 2 * EPS - 1e-12),
        stop_gap_lower=rd(joint - records[1]["joint"] - 2 * EPS - 1e-12),
        illustrative_trials=ceil(2 * log(2 * 100 / 0.01) / EPS**2),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    ans = run(args.archive)
    file = HERE / "result.json"
    if args.write:
        file.write_text(json.dumps(ans, indent=2) + "\n")
    assert ans == json.loads(file.read_bytes())
    print("All copy comparisons checked")
