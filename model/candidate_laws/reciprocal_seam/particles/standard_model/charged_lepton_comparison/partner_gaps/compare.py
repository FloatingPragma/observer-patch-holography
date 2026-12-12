"""Joint weak purity and a linear difference of two energy readings."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ..defect_histories.current import contacts
from ..independent_energy.five import PAIRS, doublets, pair_product
from ..independent_energy.relay import TRIPLES, kernel, native, seven_basis
from ..release_energy.chart import tree_field, dot
from ..weak_reactions.cascade import CAMERA, records

HERE = Path(__file__).resolve().parent


def incidence(n, j):
    slots = range(n)
    rows = list(combinations(slots, j - 1)) if j else []
    cols = list(combinations(slots, j))
    return np.array(
        [[int(set(x) <= set(y)) for y in cols] for x in rows], dtype=int
    ).reshape((len(rows), len(cols)))


def group_identity(m):
    for j in range(m + 1):
        down = incidence(m, j)
        up = incidence(m, j + 1).T
        size = down.shape[1]
        assert np.array_equal(
            down.T @ down - up.T @ up, (2 * j - m) * np.eye(size, dtype=int)
        )
    return m + 1


def audit(words, gaps, reader, tags):
    """All possible sharp gap eigenvectors in the weak subspace and the selected span."""
    n = 2 * len(words[0]) + 1
    a = sp.Matrix([[int(i in w) for i in range(n)] for w in words])
    assert reader == sp.Matrix(incidence(n, n // 2).tolist())
    weak = kernel(reader)
    assert not any(reader * tags)
    # Canonical intercept convention for fixed total count absorbs the first coefficient.
    design = sp.ones(len(words), 1).row_join(a[:, 1:])
    row = (design.T * design).inv() * design.T * sp.Matrix(gaps)
    assert design * row == sp.Matrix(gaps)
    fields = [sp.S.Zero, *list(row)[1:]]
    groups = [[i for i, x in enumerate(fields) if x == q] for q in sorted(set(fields))]
    odd = [g for g in groups if len(g) % 2]
    allowed = (
        row[0] + sum(len(g) // 2 * fields[g[0]] for g in groups)
        if len(odd) == 1
        else None
    )
    check = {g: [] for g in sorted(set(gaps))}
    D = sp.diag(*gaps)
    for g, result in check.items():
        for span in [weak, tags]:
            block = span * kernel((D - g * sp.eye(len(words))) * span)
            for i, w in enumerate(words):
                if any(block[i, :]):
                    assert g == allowed
                    assert all(len(set(q) & set(w)) == len(q) // 2 for q in groups)
            result.append(block.cols)
    assert sum(v[0] for v in check.values()) <= weak.cols
    assert sum(v[1] for v in check.values()) <= tags.cols
    return dict(
        gap_by_word=list(map(str, gaps)),
        intercept=str(row[0]),
        coefficients=list(map(str, fields)),
        equal_coefficient_groups=groups,
        allowed_gap=str(allowed) if allowed is not None else None,
        sharp_dimensions_weak_and_selected={str(k): v for k, v in check.items()},
        rank_escaping_weak_kernel=(reader * D * tags).rank(),
    )


def run(collider):
    base = json.loads((HERE.parent / "defect_histories/readings.json").read_bytes())
    five = json.loads((HERE.parent / "independent_energy/five.json").read_bytes())
    relay = json.loads(
        (HERE.parent / "independent_energy/seven_relay.json").read_bytes()
    )
    data = (collider / CAMERA).read_bytes()
    assert (
        sha256(data).hexdigest()
        == base["digests"]["camera"]
        == relay["layout"]["camera_sha256"]
    )
    assert base["manifests"] == relay["layout"]["manifests"]
    camera = json.loads(data)["nodes"]
    graph, *_ = records(camera)
    for record in camera:
        if record[0] in graph:
            graph.nodes[record[0]]["record"] = record
    five_meter, _, three = doublets()
    placements = []
    for test in base["weak_response"]["neutral_electric_comparison"]:
        att = test["attachment"]
        setup, basis, _, flux = contacts(
            graph, five["path"], collider, base["digests"]["wasm"], att, five
        )
        assert setup["probe"] == test["probe"]
        gaps = []
        for i, pair in enumerate(PAIRS):
            word = [4 if j in pair else 5 for j in range(5)] + [4]
            opposite = [9 - x for x in word]
            charged, neutral = [tree_field(setup, x) for x in (word, opposite)]
            prices = [sp.Rational(dot(e, e)) / 36 for e in (charged, neutral)]
            native_costs = [
                sp.Rational(int(sum(flux[basis[tuple(x)]] ** 2)), 144)
                for x in (word, opposite)
            ]
            assert str(native_costs[1]) == test["neutral_path_work"][i]
            gaps.append(prices[1] - prices[0])
        placements.append(
            dict(probe=setup["probe"], **audit(PAIRS, gaps, five_meter, three))
        )
    raw = native(collider, relay["layout"])
    L, _, _, _, flags = seven_basis(raw)
    tags = sp.Matrix.hstack(*(v for v in flags.values() if v.cols))
    assert tags.rank() == 6
    other = []
    for probe, check in zip(
        raw["probe_readings"], relay["neutral_probes"], strict=True
    ):
        d = sp.Rational(
            probe["neutral_exterior_squares"] - raw["common_exterior_squares"], 36
        )
        assert str(d) == check["shift"]
        # The two paths on each logical link have complementary offsets.
        layout = relay["layout"]
        prices = []
        for word in TRIPLES:

            def cost(uppers):
                return sum(
                    (3 * len(set(s) - set(uppers)) - b) ** 2
                    for s, b in zip(layout["distal"], layout["offsets"], strict=True)
                )

            prices.append(cost(set(range(7)) - set(word)) - cost(word))
        assert prices == [0] * 35
        report = audit(TRIPLES, [d] * 35, L, tags)
        assert report["sharp_dimensions_weak_and_selected"] == {str(d): [14, 6]}
        other.append(dict(probe=check["probe"], **report))
    # A changed reading on the same five modes. A projector onto an internally
    # selected mode is not a linear difference of one-site energies.
    v = three[:, 0] + three[:, 1]
    R = v * v.T / (v.T * v)[0]
    assert R * R == R and not any(five_meter * R) and R != sp.diag(*R.diagonal())
    left = pair_product(0, 2, 3, 4)
    right = pair_product(0, 1, 2, 4)
    assert R == left * left.T
    T = right * right.T
    # Evolution through pi of this projector is I-2R. The channel is closed.
    out = (sp.eye(10) - 2 * R) * three[:, 1]
    assert out == (three[:, 1] - three[:, 0]) / 2
    second = (sp.eye(10) - 2 * T) * out
    assert second == -three[:, 0] / 2 + (three[:, 1] - three[:, 2]) / 4
    assert (second.T * second)[0] == 1

    # A diagonal alternative violating the four-site affine identity.
    def column(weights):
        return sp.Matrix([weights.get(str(i) + str(j), 0) for i, j in PAIRS])

    square = column({"01": 1, "12": -1, "23": 1, "03": -1})
    bow = column({"02": 1, "04": -1, "24": -1, "13": -1, "14": 1, "34": 1})
    changed = sp.diag(*[x * x for x in square])
    assert not any(five_meter * square) and not any(five_meter * bow)
    assert changed * square == square and not any(changed * bow)
    assert (square.T * bow)[0] == 0 and (bow.T * bow)[0] == 6
    return dict(
        release=base["release"],
        manifests=base["manifests"],
        digests=base["digests"],
        group_identity_checks=sum(group_identity(m) for m in range(1, 10)),
        convention="neutral with lower probe minus charged with upper probe, full field work",
        five_upper_pairs=list(PAIRS),
        seven_upper_triples=list(TRIPLES),
        five_probes=placements,
        seven_probes=other,
        changed_comparison=dict(
            operator="neutral-only phase pi on odd 02 and 34 together, then on odd 01 and 24 together",
            from_middle_after_first=["3/4", "1/4", "0"],
            from_middle_after_both=["3/4", "1/16", "3/16"],
            loss="0",
        ),
        nonaffine_diagonal=dict(
            square=list(map(int, square)), bow=list(map(int, bow)), gaps=[1, 0]
        ),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    a = cli.parse_args()
    output = json.dumps(run(a.collider), indent=2) + "\n"
    if a.verify:
        assert output == (HERE / "readings.json").read_text()
        print("Verified partner gaps, purity and the changed interaction.")
    else:
        print(output, end="")
