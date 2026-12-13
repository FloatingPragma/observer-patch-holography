"""Fresh terminal copies at every local count, grouped by certified preparation."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector


HERE = Path(__file__).parent
ENDS = (2582, 3000, 7904, 13952)
STOPS = (0, 1, 2, 4, 2582, 3000, 7904, 7905, 13951, 13952)
COLUMNS = (
    "lower_A",
    "lower_H",
    "lower_B",
    "occupied_B",
    "odd_AB",
    "marked_lower_B",
    "marked_occupied_B",
    "marked_odd_AB",
)


def history(charge, write, birth_first, reference, horizon=ENDS[-1]):
    """Canonical order A,H,B. The second bank copies every word on every visit."""
    order = 1 if birth_first else -1
    a = 5 if charge == -3 else 4
    edges = ((0, 1), (0, 2))[::order]
    s = Sector(edges, {0: a, 1: 9 - a, 2: 0}, (write, reference)[::order])
    ab = edges.index((0, 2))
    parity = s.swaps[ab]
    words = np.array(s.words)
    delta = np.array(s.fluxes)[:, ab] - reference
    np.testing.assert_array_equal(delta, 3 * (words[:, 2] == 5))
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    copies = [abs(g) ** 2 for g in gates]
    v = np.empty((horizon + 1, 6), complex)
    m = np.empty(v.shape, float)
    v[0] = s.launch()
    m[0] = abs(v[0]) ** 2
    for j in range(horizon):
        v[j + 1] = gates[j % 2] @ v[j]
        m[j + 1] = copies[j % 2] @ m[j]
    p = abs(v) ** 2
    lower = words == 5
    occupied = words[:, 2] != 0
    for bank in (p, m):
        np.testing.assert_allclose(bank.sum(axis=1), 1, rtol=0, atol=2e-11)
    odd = np.sum(abs(v - v[:, parity]) ** 2, axis=1) / 4
    assert not np.any(parity == np.arange(len(parity)))
    return np.column_stack(
        [p @ lower, p @ occupied, odd, m @ lower[:, 2], m @ occupied, m.sum(axis=1) / 2]
    )


def paired(p, lag):
    x, y = p[:-lag], p[lag:]
    independent = float(x.mean() * y.mean())
    linked = float(np.mean(x * y))
    return [linked, independent, linked - independent]


def ranges(series, ends=ENDS):
    banks = []
    start = 2
    for stop in ends:
        t = series[start : stop + 1 : 2]
        banks.append(
            dict(
                first=start,
                last=stop,
                means=t.mean(axis=0).tolist(),
                lag2=paired(t[:, 2], 1),
                lag8=paired(t[:, 2], 4),
                marked_lag2=paired(t[:, 5], 1),
                marked_lag8=paired(t[:, 5], 4),
            )
        )
        start = stop + 2
    return banks


def classification(delta2, delta8):
    if abs(delta2) < 0.003 or delta8 > -0.006:
        return None
    return 3 if delta2 < 0 else 0


def family(case):
    return (
        case["charge"][0],
        case["strict_write"][0],
        case["priority"][0] < case["priority"][1],
    )


def joined(data, prefix=None):
    anchors = json.loads((HERE / "follow.json").read_bytes())
    assert anchors["manifest_sha256"] == data["reference_manifest"]
    lookup = {x["archived"]["witness"]: x for x in anchors["cases"]}
    for row in data["catalogue"]:
        ref = lookup[row["witness"]]
        assert row["same_comparisons"] and row["owners"] == ref["archived"]["owners"]
        assert row["footprint"] == ref["archived"]["footprint"]
        yield "catalogue", dict(**ref, arrival=row["arrival"])
    for group in ("interior", "beyond"):
        for row in data[group]:
            yield group, row

    if prefix is not None:
        raw = prefix.read_bytes()
        assert sha256(raw).hexdigest() == data["source_sha256"]
        panel = json.loads(raw)
        assert panel["manifest_sha256"] == data["manifest_sha256"]
        used = {
            i
            for cases in (data["catalogue"], data["interior"], data["beyond"])
            for case in cases
            for i in (case.get("archived", case)["owners"])
        }
        for x, a in zip(panel["cases"], data["input_cases"], strict=True):
            assert x["archived"]["owners"] == a["owners"]
            if not all(a["arrival"]):
                continue
            assert not used.intersection(a["owners"])
            used.update(a["owners"])
            yield "prefix", dict(**x, arrival=a["arrival"])


def read(path, traces=None, prefix=None):
    raw = path.read_bytes()
    data = json.loads(raw)
    assert data["schema"] == "reciprocal-seam-v4-arrival-1"
    examples = []
    tables = {}
    records = {}
    for group, row in joined(data, prefix):
        a = row["archived"]
        assert all(row["arrival"]) and [r[2] for r in row["arrival"]] == a["loads"]
        assert all(0 <= r[0] <= data["version_limit"] for r in row["arrival"])
        c, w, first = family(a)
        assert c in (-3, 0) and w == c + 3 * (a["loads"][0] == 2)
        assert a["booked"] == [-c, c] and a["reset"] == [0, 0]
        arms = []
        for reference, key in ((0, "v4"), (-1, "shifted_gate")):
            code = (c, w, first, reference)
            if code not in tables:
                label = f"panel_{len(tables):02d}"
                tables[code] = label
                series = history(*code)
                records[label] = dict(
                    charge_A=c,
                    write_AH=w,
                    birth_first=first,
                    gate_reference=reference,
                    stops=series[list(STOPS)].tolist(),
                    ranges=ranges(series),
                )
                if traces is not None:
                    traces[label] = series
            label = tables[code]
            arms.append(label)
            profile = records[label]
            for check in row[key]:
                m = profile["stops"][STOPS.index(check["count"])]
                np.testing.assert_allclose(
                    m[2:7],
                    [
                        check[k]
                        for k in (
                            "lower",
                            "occupied",
                            "odd",
                            "copied_lower",
                            "copied_occupied",
                        )
                    ],
                    atol=1e-12,
                    rtol=0,
                )
            for band in profile["ranges"]:
                assert (
                    classification(band["lag2"][2], band["lag8"][2]) == a["booked"][0]
                )
                assert (
                    classification(band["marked_lag2"][2], band["marked_lag8"][2])
                    is None
                )
        examples.append(
            dict(
                group=group,
                owners=a["owners"],
                birth=a["birth"],
                gate=a["gate"],
                arrival=row["arrival"],
                priority=a["priority"],
                booked=a["booked"],
                source_sha256=a["source_sha256"],
                witness=a.get("witness"),
                footprint=a.get("footprint"),
                panels=arms,
            )
        )
    return dict(
        schema="reciprocal-seam-v4-local-history-1",
        run=data["run"],
        seed=data["seed"],
        manifest_sha256=data["manifest_sha256"],
        journal_sha256=data["journal_sha256"],
        arrival_sha256=sha256(raw).hexdigest(),
        journal_horizon=data["version_limit"],
        local_horizon=ENDS[-1],
        columns=list(COLUMNS),
        stops=list(STOPS),
        paired=["paired_coincidence", "independent_coincidence", "difference"],
        examples=examples,
        panels=records,
        **({"prefix_sha256": data["source_sha256"]} if prefix is not None else {}),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=HERE / "follow_arrival.json")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--traces", type=Path)
    parser.add_argument(
        "--prefix",
        type=Path,
        help="Also include matched input cases from this run's follow report",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    traces = {} if args.traces else None
    result = read(args.input, traces, args.prefix)
    if args.traces:
        np.savez_compressed(
            args.traces,
            **traces,
            count=np.arange(ENDS[-1] + 1),
            columns=np.array(COLUMNS),
            examples=json.dumps(result["examples"]),
            source=result["arrival_sha256"],
        )
    if args.output:
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        from ...runner import check

        check(result, json.loads((HERE / "long.json").read_bytes()))
    print(
        len(result["examples"]),
        "triples,",
        len(result["panels"]),
        "distinct histories,",
        ENDS[-1],
        "local counts",
    )
