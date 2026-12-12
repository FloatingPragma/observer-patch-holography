"""Collective weak conversion between two Level 202 stations, with full charge accounting."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess

import networkx as nx
from sympy import I, Matrix, Rational, eye, ones, simplify, sqrt, zeros

from ..composite_doublets.archive import LAW, MANIFEST, survey

HERE = Path(__file__).resolve().parent
PHASE = (-1 + I * sqrt(3)) / 2
CYCLE = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
REVERSE = Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])


def fixture(run):
    source_file = HERE.parent / "composite_doublets/archive.json"
    atlas = json.loads(source_file.read_bytes())
    assert atlas["manifest_sha256"] == MANIFEST and atlas["run"] == run.name
    flight = json.loads(
        (LAW / "openwave/row_02/electron_weighing/free_scale/words.json").read_bytes()
    )
    graph, pins, records = survey(run, flight["sites"])
    source = dict(
        weak=pins[atlas["hub"]],
        probe=1557806145,
        colour=atlas["representative_by_diameter_then_address"]["colour_owners"],
    )
    receiver = dict(
        weak=pins[1557806859],
        probe=1557806151,
        colour=[1557806859, 1557806862, 1557806150],
    )
    assert source["weak"] == atlas["weak_owners_in_native_slot_order"]
    assert [records[x][1] for x in source["weak"]] == [-3, -3, 0]
    assert [records[x][3] for x in source["colour"]] == [3, 1, 2]
    references = flight["colour_owners"] + [1557804352, 1557804864, 1557806861]
    # Keep all six tip contacts for their native order. Shorten both probe approaches.
    preferred = set()
    for station in [source, receiver]:
        for leaf in station["weak"]:
            preferred.add(tuple(sorted((station["colour"][0], leaf))))
        approach = nx.shortest_path(graph, station["probe"], station["colour"][0])
        preferred.update(tuple(sorted(edge)) for edge in zip(approach, approach[1:]))
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    assert preferred.issubset(edges) and len(edges) == 38
    tree = nx.Graph()
    tree.add_nodes_from(graph)
    for a, b in sorted(preferred) + edges:
        if not nx.has_path(tree, a, b):
            tree.add_edge(a, b)
    assert nx.is_tree(tree)
    return dict(
        source=source,
        receiver=receiver,
        references=references,
        sites=sorted(graph),
        edges=edges,
        tree=sorted(tuple(sorted(e)) for e in tree.edges),
        archive_selection_sha256=sha256(source_file.read_bytes()).hexdigest(),
    )


def matrices(rows):
    """An arm index and probe click specify every surviving matter and link word."""
    send = [zeros(3) for _ in range(3)]
    receive = [zeros(3) for _ in range(3)]
    for row in rows:
        slot, arm, neutral = row["initial"], row["source_arm"], row["neutral"]
        assert send[arm][:, slot] == zeros(3, 1)
        send[arm][neutral, slot] = 1
        for branch, final in row["receive_arms_and_slots"]:
            receive[branch][final, neutral] = 1
    assert receive == [a.T for a in send]
    return send, receive


def collective(arms):
    # A balanced control is prepared and read in the same equal-amplitude direction.
    return sum(arms, zeros(3)) / 3


def probabilities(density):
    weight = density.trace().simplify()
    if weight == 0:
        return ["0", "0", "0"]
    return [
        str(simplify((projector * density).trace() / weight))
        for projector in PROJECTORS
    ]


PROJECTORS = [
    sum(((PHASE ** ((-k * j) % 3)).expand() * CYCLE**j for j in range(3)), zeros(3)) / 3
    for k in range(3)
]


def experiment(rows, one):
    send, receive = matrices(rows)
    forward, backward = collective(send), collective(receive)
    # Second method. Sum the three one-site raisers on the actual charged words.
    labels = (0, 4, 5)  # vacancy, upper and lower weak stock
    charged = sorted(
        w
        for w in product(labels, repeat=3)
        if sorted(w) == ([0, 0, 5] if one else [4, 5, 5])
    )
    first = 5 if one else 4
    second = 4 if one else 5
    direct = zeros(3)
    for word in charged:
        for site, code in enumerate(word):
            if code != 5:
                continue
            raised = list(word)
            raised[site] = 4
            direct[raised.index(second), word.index(first)] += 1
    assert direct == 3 * forward == 3 * backward.T
    assert direct == (eye(3) if one else ones(3) - eye(3))
    assert direct * CYCLE == CYCLE * direct
    results = []
    for i, initial in enumerate(PROJECTORS):
        assert (
            initial.H == initial
            and initial.trace() == 1
            and simplify(initial**2 - initial) == zeros(3)
        )
        neutral = forward * initial * forward.H
        final = backward * neutral * backward.H
        reversed_word = REVERSE * neutral * REVERSE.T
        crossed = backward * reversed_word * backward.H
        # Retain the arm record on the source comparison, measuring the same bright port.
        dephased = sum((arm * initial * arm.H for arm in send), zeros(3)) / 9
        # Perform a neutral flag and charge-sector check before the second probe.
        assert simplify(neutral - neutral.trace() * initial) == zeros(3)
        assert simplify(final - final.trace() * initial) == zeros(3)
        # No use of the slot pointer has been made before the coherent comparisons.
        lower_counts = 1 if one else 2
        assert dephased.trace() == Rational(lower_counts, 9)
        all_ports = 3 * dephased.trace()
        assert all_ports == Rational(lower_counts, 3)
        results.append(
            dict(
                cycle_power=i,
                weak_multiplier=str(simplify((direct * initial).trace())),
                source_lower_any_port=str(all_ports),
                source_lower_bright=str(neutral.trace()),
                source_refusals=str(1 - neutral.trace()),
                neutral_tags=probabilities(neutral),
                both_bright=str(final.trace()),
                final_tags=probabilities(final),
                one_pair_reversed_tags=probabilities(crossed),
                source_arm_copied_bright=str(dephased.trace()),
                source_arm_copied_tags=probabilities(dephased),
            )
        )
    return dict(
        collective_numerator=[[int(x) for x in row] for row in direct.tolist()],
        denominator=3,
        measured_rank=int(direct.rank()),
        responses=results,
    )


def run(config):
    prepared = fixture(config.run)
    receipt = subprocess.run(
        ["node", str(HERE / "contacts.mjs"), str(config.collider)],
        input=json.dumps(prepared),
        text=True,
        check=True,
        capture_output=False,
        stdout=subprocess.PIPE,
    )
    native = json.loads(receipt.stdout)
    single = experiment(native["single"], True)
    split = experiment(native["three_weak"], False)
    assert [row["both_bright"] for row in split["responses"]] == [
        "16/81",
        "1/81",
        "1/81",
    ]
    assert all(row["both_bright"] == "1/81" for row in single["responses"])
    # Resolve handedness by comparing the cycle to idle with a quarter-turn reference.
    # For a fixed pair plus spectator the two chiral projectors each click half the time.
    for j in range(3):
        singlet = eye(3)[:, j] - eye(3)[:, (j + 1) % 3]
        assert probabilities(singlet * singlet.T / 2) == ["0", "1/2", "1/2"]
    assert probabilities(eye(3) / 3) == ["1/3"] * 3
    return dict(
        release="20261203-electric-seams-v1",
        run=config.run.name,
        manifest_sha256=MANIFEST,
        scope="Fresh calibrated three-arm source and detector. The archived measurements fix the aperture and source selection. Face clocks parked.",
        fixture=prepared,
        kernel=native,
        recorded_probe_codes=[4, 5, 5, 4],
        charged_packet_thirds_before_between_after=[-3, 0, -3],
        receiver_upper_when_delivery_withheld=False,
        tag_order=["uniform", "positive", "negative"],
        single=single,
        colour_singlet_and_three_weak=split,
        fixed_singlet_pair_and_spectator_tags=["0", "1/2", "1/2"],
        copied_neutral_position_tags=["1/3"] * 3,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(args), indent=2) + "\n"
    if args.verify:
        assert data == (HERE / "readings.json").read_text()
        print("Two three-arm conversions and every reciprocal booking agree.")
    else:
        print(data, end="")
