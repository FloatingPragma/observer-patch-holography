"""Decode probe delivery, complete work and marker readouts from the receipt."""

import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from ..protected_native_centre.verify import radius
from ..native_nonreal_material_contact.verify import leaves

HERE = Path(__file__).resolve().parent


def upstream(bank, starts, initial, terminal, admitted, labels):
    fills = bank["fills"]
    assert len(fills) == 2 and all(sum(x) == starts for x in fills)
    raw = [sum(f[5:]) for f in fills]
    joined = min(raw)
    assert bank["unused"] == [n - joined for n in raw]
    work = bank["held_debits"]
    assert sum(work) + bank["preparation_refusals"] == joined
    assert len(work) == len(initial) * len(terminal) + 1
    assert all(
        work[i * len(terminal) + terminal.index(row)] == 0
        for i, row in enumerate(initial)
    )
    emission = bank["emission_delivery_counts"]
    assert len(emission) == len(labels) and sum(emission) == work[-1]
    assert admitted == [i for i, row in enumerate(labels) if row[-1] is True]
    kept = sum(emission[i] for i in admitted)
    assert abs(kept / work[-1] - 0.25) <= radius(work[-1])
    emitted = bank["contact_by_delivery_category"]
    assert len(emitted) == len(admitted)
    for j, r in zip(admitted, emitted, strict=True):
        assert all(sum(leaves(q)) == emission[j] for q in r)
    return kept


def marker(bank, word, plane=1, route=False, lamp=1):
    totals = [0, 0, 0]
    for pack in bank["contact_by_delivery_category"]:
        if route:
            groups = [pack[lamp][s][1][word] for s in range(2)]
        else:
            groups = [pack[plane][1][word]]
        for read in groups:
            for pointer in read:
                for i, n in enumerate(pointer[0]):
                    totals[i] += n
    return totals


def signed(record):
    n = sum(record)
    return (record[0] - record[1]) / n, radius(n, span=2)


def lamps(bank, quadrature):
    return [
        sum(
            sum(leaves(p[quadrature][side]))
            for p in bank["contact_by_delivery_category"]
        )
        for side in range(2)
    ]


def verify(data):
    assert (
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == data["protocol_sha256"]
    )
    assert data["planes"][1] == [0, 2]
    assert data["words"][0] == [1, 1, 1] and data["words"][3] == [1, -1, -1]
    for placement, report in data["placements"].items():
        stats = {}
        for name, arm in report["arms"].items():
            forecast = arm["source_return_signed_per_admitted"]
            banks = []
            for bank in arm["stations"]:
                admitted = upstream(
                    bank,
                    data["starts_per_fill"],
                    data["source_rung_words"],
                    data["terminal_rung_words"],
                    arm["admission_bins"],
                    arm["delivery_labels"],
                )
                if "cyclic_address" in name:
                    assert lamps(bank, 2)[1] == 0
                    measured, error = signed(lamps(bank, 1))
                    assert abs(measured - sqrt(3) / 2) <= error
                    banks.append([signed(marker(bank, w, route=True)) for w in (0, 3)])
                    continue
                for q, predicted in enumerate(forecast):
                    for word, target in enumerate(predicted):
                        observed = marker(bank, word, plane=q)
                        assert abs(
                            (observed[0] - observed[1]) / admitted - target
                        ) <= radius(admitted, span=2)
                banks.append([signed(marker(bank, w)) for w in (0, 3)])
            stats[name] = banks
            print(
                f"{placement} offers, {name}: "
                + " / ".join(
                    ", ".join(f"{x:+.6f} ± {e:.6f}" for x, e in station)
                    for station in banks
                )
            )
        for i in range(2):
            for w in range(2):
                for control in (
                    "axial",
                    "copy_midpoint",
                    "posted_product",
                    "park_middle",
                ):
                    observed, allowance = stats[control][i][w]
                    assert abs(observed) <= allowance
                upper, error = stats["upper"][i][w]
                lower, width = stats["conjugate"][i][w]
                if placement == "3":
                    sign = 1 if w == 0 else -1
                    assert sign * upper > error and -sign * lower > width
                    assert abs(upper + lower) <= error + width
                else:
                    assert abs(upper) <= error and abs(lower) <= width
                for src in ("upper", "axial"):
                    x, e = stats[src][i][w]
                    y, f = stats[f"{src}_cyclic_address"][i][w]
                    assert abs(x - y) <= e + f


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
