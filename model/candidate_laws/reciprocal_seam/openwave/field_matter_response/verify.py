"""Reconstruct the response using incidence matrices and exact Gaussian amplitudes."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path

from model.executable_model.carrier import CELL_SEAMS, EMITTER_SEAM

HERE = Path(__file__).resolve().parent
SPEC = HERE / "protocol.json"
CHARGE = (0, 1, 1, 1, 0, -3, -3)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def terms(op, left, right):
    if op == "repair":
        require((left, right) == (6, 0), "unexpected repair domain")
        return [[a, b, weight, coin, 2, CHARGE[a] - CHARGE[left]]
                for coin in (0, 1) for a, b, weight in ((4, 5, 1), (5, 4, -1))]
    a, b = {"exchange": (right, left), "withhold": (left, right)}[op]
    return [[a, b, 2, None, None, CHARGE[a] - CHARGE[left]]]


def transform(electric, magnetic, incidence, h, inverse=False):
    """Apply the two linear maps using C and C-transpose on full vectors."""
    def curl(e):
        return tuple(sum(a * b for a, b in zip(row, e, strict=True)) for row in incidence)

    def scatter(b):
        return tuple(sum(x * y for x, y in zip(column, b, strict=True))
                     for column in zip(*incidence, strict=True))

    def kick(xs, ys, size):
        return tuple(x + size * y for x, y in zip(xs, ys, strict=True))

    if inverse:
        electric = kick(electric, scatter(magnetic), -h)
        magnetic = kick(magnetic, curl(electric), h)
    else:
        magnetic = kick(magnetic, curl(electric), -h)
        electric = kick(electric, scatter(magnetic), h)
    return electric, magnetic


def add_words(a, b):
    return tuple(tuple(x + y for x, y in zip(u, v, strict=True))
                 for u, v in zip(a, b, strict=True))


def reduction(paths, phase, copied):
    """Compute each projector via adding Gaussian amplitudes per trace label."""
    rows = []
    norm2 = lambda x, y: x * x + y * y
    for first, last in paths:
        f, stocks, (a, coin, collar) = first
        g, other_stocks, (b, other_coin, other_collar) = last
        require((stocks, coin, collar) == (other_stocks, other_coin, other_collar),
                "reference paths end at different material labels")
        re, im = phase[0] * b, phase[1] * b
        labels = (f, 0), (g, int(copied))
        row = {"coin": coin, "collar": collar, "stocks": list(stocks),
               "reference_times_8": [a * a, b * b, a * re * (labels[0] == labels[1]),
                                     a * im * (labels[0] == labels[1])]}
        for basis in ("X", "Y"):
            weights = []
            for sign in (1, -1):
                # For Y, the bra multiplies the route amplitude by -i.
                u, v = (re, im) if basis == "X" else (im, -re)
                amplitudes = {labels[0]: (a, 0)}
                x, y = amplitudes.get(labels[1], (0, 0))
                amplitudes[labels[1]] = x + sign * u, y + sign * v
                weights.append(str(Fraction(sum(norm2(*z) for z in amplitudes.values()), 16)))
            row[basis] = weights
        rows.append(row)
    require(len({(r["coin"], r["collar"], tuple(r["stocks"])) for r in rows}) == len(rows),
            "birth outcomes have overlapping retained labels")
    result = {"rows": rows, "outside_birth": {"X": ["0", "0"], "Y": ["0", "0"]}}
    for axis, complement in result["outside_birth"].items():
        weights = [Fraction(p) for row in rows for p in row[axis]] + list(map(Fraction, complement))
        require(all(p >= 0 for p in weights) and sum(weights) == 1, f"incomplete {axis} instrument")
    return result


def verify(receipt_path=HERE / "receipt.json"):
    protocol_bytes = SPEC.read_bytes()
    protocol = json.loads(protocol_bytes)
    receipt = json.loads(Path(receipt_path).read_text())
    geometry, prep = protocol["geometry"], protocol["preparation"]
    panels, sources = protocol["panels"], protocol["sources"]
    require(receipt["schema"] == protocol["schema"] and receipt["sources"] == sources
            and receipt["protocol_sha256"] == sha256(protocol_bytes).hexdigest(),
            "receipt provenance differs from the frozen protocol")
    require(sha256((HERE.parents[1] / "electric.py").read_bytes()).hexdigest()
            == sources["oph_electric_sha256"], "OPH electric source differs")
    faces = [tuple(face) for face in geometry["oriented_faces"]]
    require({tuple(sorted(face)) for face in faces} ==
            {t for t in combinations(geometry["ports"], 3)
             if all(e in CELL_SEAMS for e in combinations(t, 2))},
            "frozen faces differ from complete OPH carrier")
    require(len(faces) == 20 and receipt["edges"] == [list(e) for e in CELL_SEAMS],
            "incorrect field chart")
    require(tuple(geometry["repair"]) == EMITTER_SEAM["cell"], "incorrect emitter")
    require(tuple(geometry["route"]) == (*faces[0], faces[0][0]), "incorrect route")
    boundaries = [set(pairwise((*face, face[0]))) for face in faces]
    incidence = [tuple(int(e in bd) - int(e[::-1] in bd) for e in CELL_SEAMS)
                 for bd in boundaries]
    divergence = [tuple(int(a == port) - int(b == port) for a, b in CELL_SEAMS)
                  for port in geometry["ports"]]

    def budget(e):
        return tuple(sum(a * b for a, b in zip(row, e, strict=True)) for row in divergence)

    require(all(budget(row) == (0,) * 12 for row in incidence), "open field boundary")
    require(all(sum(column) == 0 for column in zip(*incidence, strict=True)),
            "inconsistent outward face orientation")
    base = {(a, b): q for a, b, q in prep["base_electric_thirds"]}
    h = Fraction(protocol["evolution"]["h"])
    fields = []
    for line in receipt["fields"]:
        word = tuple(map(Fraction, line.split()))
        require(len(word) == 50 and sum(word[30:]) == 0, "invalid field word")
        fields.append((word[:30], word[30:]))
    require(len(set(fields)) == len(fields), "duplicated field words")
    used_fields, used_terms = set(), {}
    final_records = {}
    profiles = {name: panels[name] for name in ("split", "bare_loop", "matched")}

    def check_stage(index, word, stock):
        require(type(index) is int and 0 <= index < len(fields), "unknown field word")
        require(fields[index] == word, f"different exact field word at index {index}")
        require(budget(word[0]) == tuple(CHARGE[s] for s in stock), "Gauss violation")
        used_fields.add(index)

    for name, shift in prep["backgrounds"].items():
        received = receipt["arms"][name]
        require(received["diagnostics"] == {"electric": str(shift), "magnetic": str(shift)},
                "direct field readings differ")
        d = (tuple(Fraction(shift * v) for v in incidence[0]),
             tuple(Fraction(v) for v in (shift, -shift, *([0] * 18))))
        baseline = (tuple(Fraction(base.get(edge, 0)) for edge in CELL_SEAMS),
                    (Fraction(0),) * len(faces))
        opening = add_words(baseline, d)
        check_stage(received["initial"], opening, prep["stocks"])
        comparisons = {}
        for profile, panel in profiles.items():
            branches = received["histories"][profile]
            require(len(branches) == 4 and all(len(pair) == 2 for pair in branches),
                    "missing sharp branch")
            forward = list(pairwise(geometry["route"]))
            operations = [forward[0], "step"]
            if panel["inverse_step"]:
                operations.append("inverse")
            operations.extend(forward[1:])
            if panel["reverse_route"]:
                operations.extend(pairwise(reversed(geometry["route"])))
            results = []
            for birth_index, pair in enumerate(branches):
                paths = []
                for path, data in enumerate(pair):
                    op = "exchange" if path else "withhold"
                    schedule = [("repair", tuple(geometry["repair"]), birth_index)]
                    schedule.extend(move if isinstance(move, str) else (op, move, 0)
                                    for move in operations)
                    word = opening
                    stock = list(prep["stocks"])
                    stages = data["stages"]
                    require(len(stages) == 1 + len(schedule), "incomplete sharp history")
                    check_stage(stages[0], word, stock)
                    propagated_shift = d
                    for k, (move, stage) in enumerate(zip(schedule, stages[1:], strict=True)):
                        if isinstance(move, str):
                            word = transform(*word, incidence, h, inverse=move == "inverse")
                            propagated_shift = transform(*propagated_shift, incidence, h,
                                                         inverse=move == "inverse")
                        else:
                            operation, (a, b), branch = move
                            key = f"{operation}/{stock[a]}/{stock[b]}"
                            menu = terms(operation, stock[a], stock[b])
                            used_terms[key] = menu
                            left, right, weight, coin, collar, step = menu[branch]
                            require(CHARGE[right] - CHARGE[stock[b]] == -step,
                                    "unbalanced term")
                            stock[a], stock[b] = left, right
                            edge = tuple(sorted((a, b)))
                            word = (tuple(value + (step if a < b else -step) * (e == edge)
                                          for value, e in zip(word[0], CELL_SEAMS, strict=True)), word[1])
                            if k == 0:
                                require(data["birth"] == menu[branch]
                                        and Fraction(data["sharp_weight"]) == Fraction(weight**2, 4),
                                        "incorrect native birth record")
                                source_label = weight, coin, collar
                        check_stage(stage, word, stock)
                        if shift:
                            prior = receipt["arms"]["blank"]["histories"][profile][birth_index][path]
                            require(word == add_words(fields[prior["stages"][k + 1]], propagated_shift),
                                    "common translated field difference failed")
                    require(data["stocks"] == stock, "incorrect final material record")
                    paths.append((word, tuple(stock), source_label))
                results.append(paths)
            for path in (0, 1):
                require(sum(Fraction(row[path]["sharp_weight"]) for row in branches) == 1,
                        "incomplete sharp booked law")
            comparisons[profile] = results
        final_records[name] = comparisons
        for key, panel in panels.items():
            profile, = (p for p, definition in profiles.items()
                        if (panel["inverse_step"], panel["reverse_route"]) ==
                        (definition["inverse_step"], definition["reverse_route"]))
            phase = {"one": (1, 0), "i": (0, 1), "i^B0": {0: (1, 0), 1: (0, 1), -1: (0, -1)}[shift]}
            expected = reduction(comparisons[profile], phase[panel["phase"]], panel["copy"])
            require(received["readings"][key] == expected, f"{name}/{key}: reduced outcome law differs")

    require(used_fields == set(range(len(fields))), "unused field evidence")
    require(used_terms == receipt["terms"], "used primitive domain differs from kernel")
    require(set(receipt["arms"]) == set(prep["backgrounds"]), "background menu differs")
    for name, arm in receipt["arms"].items():
        for key, readout in arm["readings"].items():
            if key != "changed_phase":
                require(readout == receipt["arms"]["blank"]["readings"][key], f"{key}: exact translated law differs")
            for row in readout["rows"]:
                charged = row["stocks"][0] == 5
                xy = {"split": (1, 0) if not charged else (0, 0),
                      "bare_loop": (1, 0) if not charged else (0, 0),
                      "matched": (1, 0), "quarter_turn": (0, 1), "copied": (0, 0),
                      "changed_phase": {"blank": (1, 0), "forward": (0, 1), "reversed": (0, -1)}[name]}
                require(row["reference_times_8"] == [1, 1, *xy[key]],
                        f"{name}/{key}: phase or path control failed")
        for profile in profiles:
            for bypass, route in final_records[name][profile]:
                charged = route[1][0] == 5
                if charged and profile == "split":
                    require(route[0][1][0] - bypass[0][1][0] == -1, "charged split witness differs")
                if charged and profile == "bare_loop":
                    require(route[0][0][CELL_SEAMS.index((0, 11))]
                            - bypass[0][0][CELL_SEAMS.index((0, 11))] == 3, "bare loop witness differs")
    return len(fields), len(used_terms)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=HERE / "receipt.json")
    args = parser.parse_args()
    words, menus = verify(args.receipt)
    print(f"Verified {words} exact field words, {menus} used stock menus and every material/reference outcome.")


if __name__ == "__main__":
    main()
