"""Compare the D/F filter and two independent collision arms on the same launches."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

FILE = Path(__file__).with_suffix(".json")
PINS = {
    "collision_paths": "121fd5fa1319699d1c54e5eb01de7e23279e71c60c644421071e7b7a1accf649",
    "kinematic_source": "86f71d4ca64ab7422b188a2dcc61bcd956129451e32f05db2b3eccaf05f4df5f",
    "collision_source": "a25f3984f136cc4685ea6b4ac5d36807504ee368cc64837842fe78d26eec7e9e",
}
EPS = 0.002


def extract(root):
    """Optional check against the exact three files, without importing the readers."""
    data = []
    for name, pin in PINS.items():
        buf = (root / (name + ".json")).read_bytes()
        if sha256(buf).hexdigest() != pin:
            raise ValueError(name)
        data.append(json.loads(buf))
    paths, filters, trials = data
    assert trials["apparatus_sha256"] == PINS["collision_paths"]
    assert trials["launches_sha256"] == PINS["kinematic_source"]
    assert paths["chart_sha256"] == filters["registration_sha256"]
    assert len({r["manifest_sha256"] for r in data}) == 1
    tags = [f"{i}.{n}" for i in range(9) for n in filters["colour_writes"]]
    assert trials["settings"][5:] == tags
    arms = [paths["line"][6::-1], paths["line"][-7:]]

    def alternating(bank):
        masks = [trials["masks"].index(j) for j in (5, 10)]
        c = np.asarray(bank["joint"])[5:, 5:, masks].sum(axis=2)
        assert np.array_equal(c, c.T)
        return c.tolist()

    left, right = trials["trials"]
    assert alternating(left) == alternating(right)
    assert left["receivers"] == arms[0][:4]
    assert right["receivers"] == trials["filtered"]["receivers"] == arms[1][3:]
    return dict(
        manifest_sha256=paths["manifest_sha256"],
        source_sha256=PINS,
        arms=arms,
        settings=tags,
        copies=filters["mark_copies"],
        grid=trials["grid"],
        df=[t for row in filters["records"] for t in row["DF"]],
        ordinary=alternating(left),
        changed=alternating(trials["filtered"]),
    )


def compare(record):
    bins = np.asarray(record["df"])
    assert np.all(bins.sum(axis=2) == record["copies"])
    a, g, x, y, u, v = bins[:, :, :2].reshape(18, 6).T / record["copies"]
    z = ((x - y) + 1j * (u - v)) / 2
    t = a * g - abs(z) ** 2
    assert min(t) > 0 and min(g) > 0
    h = np.sqrt(t) / g
    pts = np.column_stack((z.real / g, z.imag / g, h))
    d = ((pts[:, None] - pts) ** 2).sum(axis=2)
    pred = (np.outer(a, g) + np.outer(g, a) - 2 * np.outer(z, z.conj()).real) / 32
    # The collision draws one of D,F at random on each arm.
    w = a + g + 2 * (abs(z.real) + abs(z.imag))
    radius = (EPS * (w[:, None] + w) + 6 * EPS**2) / 32
    c, changed = [np.array(record[k]) / record["grid"] for k in ("ordinary", "changed")]
    radius += 2 / record["grid"]

    def normalize(m):
        diag = m.diagonal()
        return m / np.sqrt(np.outer(diag, diag))

    ratio = normalize(c)
    via = 2 * np.outer(h, h) * (ratio - 1)
    return dict(
        max_absolute_error=float(abs(c - pred).max()),
        max_allowed=float(radius.max()),
        max_fraction_of_allowance=float((abs(c - pred) / radius).max()),
        max_changed_error=float(abs(changed - pred / 4).max()),
        ignoring_transmission=float(abs(changed - pred).max()),
        max_normalized_change=float(abs(normalize(changed) - ratio).max()),
        max_squared_range_difference=float(abs(d - via).max()),
        examples_D_cosh_via=[
            [float(m[0, j]) for m in (d, ratio, via)] for j in (8, 12)
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, help="optional carrier_motion directory")
    args = parser.parse_args()
    saved = json.loads(FILE.read_bytes())
    if args.verify and extract(args.verify) != saved:
        raise ValueError("paired range extracts differ")
    print(json.dumps(compare(saved), indent=2))
