"""Finite information in the agreed primary and booked readings of one cut."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import fsum, log2
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PROFILE = "20fc83013bc60aa78974d2a1b781f503bd2054a861594825382ec77b79d9ad49"
CATALOGUE = "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86"
SITE = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"
COLUMNS = ["u", "delivery", "shape", "edges", "class_id", "count"]
U, D, S, E, C = range(5)


def checked(raw, expected):
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def verify_index(profile, folder):
    """Count all indexed IDs independently, including first IDs per group."""
    index = profile["index"]
    raw = gzip.decompress((folder / index["file"]).read_bytes())
    assert len(raw) == index["expanded"] and sha256(raw).hexdigest() == index["sha256"]
    data = iter(raw)

    def next_id():
        x = 0
        for shift in range(0, 56, 7):
            byte = next(data)
            x += (byte & 127) << shift
            if byte < 128:
                return x
        raise ValueError("Overlong unsigned integer")

    component = 7904 * 10**10
    counts = [0] * len(profile["groups"])
    for _ in range(profile["footprints"]):
        delta, group = next_id(), next_id()
        assert delta > 0
        component += delta
        if not counts[group]:
            assert component == profile["groups"][group]["first_id"]
        counts[group] += 1
    assert next(data, None) is None
    assert counts == [g["count"] for g in profile["groups"]]


def inputs(args):
    filename = f"{RUN}/manifest.json"
    if args.online:
        with urlopen(
            f"{SITE}{RELEASE}/observations/{filename}", timeout=30
        ) as response:
            raw = response.read()
    else:
        raw = (args.archive / filename).read_bytes()
    manifest = checked(raw, MANIFEST)
    assert (manifest["run"], manifest["release"]) == (RUN, RELEASE)
    data = args.collider / "docs/LSS/data"
    profile = checked((data / f"profiles/{RUN}.json").read_bytes(), PROFILE)
    verify_index(profile, data / "profiles")
    survey_file = (
        LAW / f"openwave/flux_settling_20261203/excitation_catalogue/{RUN}.json"
    )
    survey = checked(
        survey_file.read_bytes(),
        "f317b1025e33b4aaa0108a3c5a7ee094f1495b5dd83f7bbf5b4c032225f8863e",
    )
    register_file = LAW / "particles/defect_weighing/catalogue/register.json"
    register = next(
        row for row in json.loads(register_file.read_bytes()) if row["run"] == RUN
    )
    assert (
        register["signed_catalogue_sha256"] == CATALOGUE
        and register["run_manifest_sha256"] == MANIFEST
    )
    for obj in (survey, profile):
        assert (obj["run"], obj["release"]) == (RUN, RELEASE)
        assert (
            obj["catalogue_sha256"] == CATALOGUE
            and obj["native_manifest_sha256"] == MANIFEST
        )
    assert survey["reporting_owners"] == manifest["reporting_owners"]
    assert (
        profile["truncated_components"]
        == survey["coverage"]["boundary_truncated_components_in_signed_seam_census"]
    )

    cells = Counter()
    by_id = {row["class_id"]: row for row in survey["classes"]}
    receipts = defaultdict(Counter)
    energies = defaultdict(Counter)
    for g in profile["groups"]:
        c, shape, edges, d, n = (
            g[k] for k in ("class_id", "shape", "edges", "readout_group", "count")
        )
        moved = g["moving_primary_seams"]
        assert 0 <= moved <= edges and n > 0 and shape == by_id[c]["shape"]
        lo, hi, booked = (g[k] for k in ("lower_z", "upper_z", "third_receipts"))
        assert 0 <= lo + hi <= booked
        expected = (
            "both"
            if lo and hi
            else "lower_only"
            if lo
            else "upper_only"
            if hi
            else "other_axes_only"
            if booked
            else "no_third_receipt"
        )
        assert d == expected
        for key in ("lower_z", "upper_z", "third_receipts"):
            receipts[c][key] += g[key] * n
        energies[str(c)][str(Fraction(moved, 2))] += n
        cells[moved / 2, d, shape, edges, c] += n

    assert energies == register["by_class"]
    assert (
        sum(cells.values()) == survey["totals"]["footprints"] == profile["footprints"]
    )
    assert (
        sum(k[E] * n for k, n in cells.items())
        == survey["totals"]["seams"]
        == profile["strict_links"]
    )
    assert (
        sum(r["third_receipts"] for r in receipts.values())
        == survey["totals"]["deliveries"]
    )
    assert project(cells, (D,)) == {
        (d,): r["footprints"] for d, r in survey["receiver_groups"].items()
    }
    populations = project(cells, (C,))
    assert set(populations) == {(c,) for c in by_id}
    for c, r in by_id.items():
        assert populations[c,] == r["footprints"]
        assert all(
            receipts[c][k] == r[k] for k in ("lower_z", "upper_z", "third_receipts")
        )
    assert len(project(cells, (C, E, S))) == len(by_id)
    return profile, cells


def project(cells, axes):
    bins = Counter()
    for key, n in cells.items():
        bins[tuple(key[i] for i in axes)] += n
    return bins


def partition(cells, axes):
    groups = defaultdict(dict)
    for key, n in cells.items():
        groups[tuple(key[i] for i in axes)][key] = n
    return groups


def entropy(cells, axes):
    total = sum(cells.values())
    return fsum(n * log2(total / n) for n in project(cells, axes).values()) / total


def info(cells, x, y, given=()):
    """Conditional mutual information, checked against entropy differences."""

    def contribution(group):
        a, b, n = project(group, x), project(group, y), sum(group.values())
        return fsum(
            k * log2(k * n / (a[key[: len(x)]] * b[key[len(x) :]]))
            for key, k in project(group, x + y).items()
        )

    mi = fsum(map(contribution, partition(cells, given).values())) / sum(cells.values())

    def h(z):
        return entropy(cells, z + given) - entropy(cells, given)

    assert abs(mi - (h(x) + h(y) - h(x + y))) < 1e-12
    assert -1e-12 <= mi <= min(h(x), h(y)) + 1e-12
    return mi


def describe(cells, shape=None, edges=None):
    joint = info(cells, (C,), (U, D))
    bits = dict(
        h_class=entropy(cells, (C,)),
        h_u=entropy(cells, (U,)),
        h_delivery=entropy(cells, (D,)),
        i_class_u=info(cells, (C,), (U,)),
        i_class_delivery=info(cells, (C,), (D,)),
        i_class_joint=joint,
        h_class_given_joint=entropy(cells, (C,)) - joint,
    )
    return dict(
        shape=shape,
        edges=edges,
        count=sum(cells.values()),
        classes=len(project(cells, (C,))),
        **{k: round(abs(v), 12) for k, v in bits.items()},
    )


def analyse(p, cells):
    # Failure controls for null, perfect and product readings with fixed marginals.
    assert info(cells, (C,), ()) == 0
    assert abs(info(cells, (C,), (C,)) - entropy(cells, (C,))) < 1e-12
    product = {
        x + y: a * b
        for x, a in project(cells, (C,)).items()
        for y, b in project(cells, (U, D)).items()
    }
    assert info(product, (0,), (1, 2)) == 0
    conditional = {}
    for key, reading in [("u", (U,)), ("delivery", (D,)), ("joint", (U, D))]:
        conditional[f"i_class_{key}_given_edges"] = info(cells, (C,), reading, (E,))
        conditional[f"i_shape_{key}_given_edges"] = info(cells, (S,), reading, (E,))
        conditional[f"i_class_{key}_given_shape_edges"] = info(
            cells, (C,), reading, (S, E)
        )
        conditional[f"i_edges_{key}"] = info(cells, (E,), reading)
        chain = (
            conditional[f"i_edges_{key}"]
            + conditional[f"i_shape_{key}_given_edges"]
            + conditional[f"i_class_{key}_given_shape_edges"]
        )
        assert abs(chain - info(cells, (C,), reading)) < 1e-12
    posterior = partition(cells, (U, D))

    def best(rows):
        return max(project(rows, (C,)).values())

    singleton = [
        sum(rows.values())
        for rows in posterior.values()
        if len(project(rows, (C,))) == 1
    ]
    reverse = dict(
        observed_bins=len(posterior),
        single_class_bins=len(singleton),
        single_class_footprints=sum(singleton),
        modal_class_hits=best(cells),
        modal_class_hits_given_joint=sum(map(best, posterior.values())),
    )
    return dict(
        schema="rs.shape-information.v1",
        release=RELEASE,
        run=RUN,
        native_manifest_sha256=MANIFEST,
        catalogue_sha256=CATALOGUE,
        profile_sha256=PROFILE,
        index_sha256=p["index"]["sha256"],
        footprints=p["footprints"],
        strict_links=p["strict_links"],
        truncated_components=p["truncated_components"],
        overall=describe(cells),
        by_shape=[
            describe(rows, shape=s)
            for (s,), rows in sorted(partition(cells, (S,)).items())
        ],
        by_seams=[
            describe(rows, edges=e)
            for (e,), rows in sorted(partition(cells, (E,)).items())
        ],
        by_shape_seams=[
            describe(rows, s, e)
            for (s, e), rows in sorted(partition(cells, (S, E)).items())
        ],
        conditional={k: round(v, 12) for k, v in conditional.items()},
        reverse=reverse,
        columns=COLUMNS,
        cells=[[*key, n] for key, n in sorted(cells.items())],
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--collider", type=Path, default=LAW.parents[3] / "large-defect-collider"
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--archive",
        type=Path,
        default=Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
        / RELEASE
        / "observations",
    )
    group.add_argument("--online", action="store_true")
    parser.add_argument("--write", action="store_true")
    result = parser.parse_args()
    summary = analyse(*inputs(result))
    csv_file = io.StringIO()
    writer = csv.DictWriter(
        csv_file, fieldnames=summary["overall"], lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(summary["by_shape_seams"])

    def encode(x):
        return json.dumps(x, allow_nan=False, separators=(",", ":"))

    text = (
        "{\n"
        + ",\n".join(f'  "{k}": ' + encode(v) for k, v in summary.items())
        + "\n}\n"
    )
    for name, data in [
        ("summary.json", text),
        ("shape-seams.csv", csv_file.getvalue()),
    ]:
        if result.write:
            (HERE / name).write_text(data, encoding="utf-8")
        else:
            assert (HERE / name).read_text(encoding="utf-8") == data, name
    for k in ("overall", "conditional", "reverse"):
        print(k, summary[k])
    print(len(summary["cells"]), "nonempty cells")


if __name__ == "__main__":
    main()
