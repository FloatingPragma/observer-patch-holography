"""Offline exact replay of the charged-single proposal, using only bounded data.

Python 3.11+ and SymPy are sufficient. No OPH/LDC imports, network, sampling or
archive downloads occur. Full source acquisition and the prior archive decoder
are separate, explicitly linked records. Default: verify the saved headline;
--write explicitly reconstructs it. The script does not update a public grade.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as s

HERE = Path(__file__).resolve().parent
N = (0, 1, 1, 1, 1, 1, 2)
q = (0, 1, 1, 1, 0, -3, -3)
Q = s.diag(0, 0, 0, 0, 0, 1, 0)


def require(value, message):
    if not value:
        raise ValueError(message)


def rational(value):
    return s.Rational(str(value))


def reduced(left, right, endpoint):
    rho = s.zeros(7)
    for a, x in left.items():
        for b, y in right.items():
            if a[:endpoint] + a[endpoint + 1:] == b[:endpoint] + b[endpoint + 1:]:
                rho[a[endpoint], b[endpoint]] += x * s.conjugate(y)
    return s.simplify(rho)


def material(receipt):
    columns = {}
    for entry in receipt["columns"]:
        key = (entry["operation"], *entry["input"])
        terms = {(t["left"], t["right"], t["changeThirds"], t["coin"], t["collar"]):
                 s.Rational(t["amplitudeHalves"], 2) for t in entry["terms"]}
        require(key not in columns and len(terms) == len(entry["terms"]), "Duplicate native record")
        columns[key] = terms
    require(len(columns) == 147, "Expected all 49 inputs of three native operations")
    for op in ("repair", "exchange", "withhold"):
        for a, b in product(range(7), repeat=2):
            if op == "repair" and (a, b) in ((0, 6), (6, 0)):
                expected = {(x, y, q[x] - q[a], coin, N[a] - N[b]): amp
                            for coin in (0, 1) for x, y, amp in
                            ((4, 5, s.Rational(1, 2)), (5, 4, -s.Rational(1, 2)))}
            else:
                x, y = (b, a) if op == "exchange" else (a, b)
                expected = {(x, y, q[x] - q[a], None, None): s.Integer(1)}
            require(columns[(op, a, b)] == expected, f"Native law mismatch: {(op, a, b)}")
            for (x, y, current, _, _), amp in expected.items():
                require(N[x] + N[y] == N[a] + N[b] and q[x] + q[y] == q[a] + q[b],
                        "Native branch breaks load/charge conservation")
                require(current == q[x] - q[a], "Signed current mismatch")
    outputs = sorted({w for (op, _, _), ts in columns.items() if op == "repair" for w in ts}, key=str)
    ids = {w: i for i, w in enumerate(outputs)}
    W = s.SparseMatrix(len(outputs), 49, {})
    for a, b in product(range(7), repeat=2):
        for w, amp in columns[("repair", a, b)].items():
            W[ids[w], 7 * a + b] = amp
    require(W.H * W == s.eye(49), "Native blank-input map fails isometry")
    return columns, list(W.shape)


def evaluate(receipt):
    columns, shape = material(receipt)
    descents = [(a, b, x, y) for a, b, x, y in product(range(3), repeat=4)
                if a + b == x + y and x * x + y * y < a * a + b * b]
    require(descents == [(0, 2, 1, 1), (2, 0, 1, 1)], "Unexpected conservative ternary descent")
    load = s.diag(*(int(n == 1) for n in N))
    charge = s.diag(*(int(v == -3) for v in q))
    require(load.rank() == 5 and charge.rank() == 2 and load * charge == Q, "Wrong joint identification")
    heralds = []
    for a, b in ((6, 0), (0, 6)):
        terms = columns[("repair", a, b)]
        require(all(reduced(terms, terms, e).rank() == 2 for e in (0, 1)), "Unread pair incorrectly declared sharp")
        source_rows = []
        for flux in sorted({w[2] for w in terms}):
            branch = {w: amp for w, amp in terms.items() if w[2] == flux}
            weight = sum(s.conjugate(x) * x for x in branch.values())
            side = next(e for e in (0, 1) if all(w[e] == 5 for w in branch))
            require(weight == s.Rational(1, 2) and reduced(branch, branch, side) == weight * Q,
                    "Herald fails complete local-state prediction")
            source_rows.append({"current_thirds": flux, "charged_endpoint": side,
                                "weight": str(weight), "conditional_acceptance": "1"})
        require(sum(rational(h["weight"]) for h in source_rows) == 1, "Lost source denominator")
        unchanged = columns[("withhold", a, b)]
        require(all(s.trace(Q * reduced(unchanged, unchanged, e)) == 0 for e in (0, 1)),
                "Inactive source passes the single reader")
        heralds.append({"source": [a, b], "complete_positive_weight_heralds": source_rows,
                        "unread_local_rank": 2, "withhold_acceptances": ["0", "0"]})
    for side in (0, 1):
        def col(peer):
            return columns[("repair", 5, peer)] if side == 0 else columns[("repair", peer, 5)]
        for a, b in product(range(7), repeat=2):
            require(reduced(col(a), col(b), side) == (Q if a == b else s.zeros(7)),
                    "Off-diagonal peer matrix unit changes local state")
    for instrument in receipt["instruments"]:
        require([b["herald"] for b in instrument["branches"]] == [0, 1, "refused"], "Incomplete instrument")
        source = (6, 0) if instrument["orientation"] == "double_to_vacancy" else (0, 6)
        require({tuple(x) for x in instrument["labels"]} == {w[:3] for w in columns[("repair", *source)]},
                "Instrument code does not match the native source")
        require(sum(rational(b["weight"]) for b in instrument["branches"]) == 1, "Instrument weight lost")
        for branch in instrument["branches"]:
            h = branch["herald"]
            weight = s.Rational(1, 2) if h != "refused" else s.Integer(0)
            require(rational(branch["weight"]) == weight, "Wrong instrument herald probability")
            density = [s.Integer(0)] * 8
            if h != "refused":
                density[6 * h] = weight
            require([rational(v) for v in branch["density"]] == density, "Post-herald density mismatch")
            for arm in ("repeated", "exchanged"):
                require([x["outcome"] for x in branch[arm]] == [0, 1, "refused"], "Read/refusal omitted")
                desired = h if arm == "repeated" else (1 - h if h != "refused" else "refused")
                for x in branch[arm]:
                    require(rational(x["weight"]) == (weight if x["outcome"] == desired else 0),
                            "Meter fails the repeat/exchange comparison")
    require(len(receipt["instruments"]) == 2, "Missing source orientation")
    exchange = []
    for peer in range(7):
        terms = columns[("exchange", 5, peer)]
        accept = s.trace(Q * reduced(terms, terms, 0))
        require(accept == int(peer == 5), "Exchange sensitivity failed")
        exchange.append(str(accept))
    X = s.Matrix([[0, 1], [1, 0]])
    U = (s.eye(2) + s.I * X) / s.sqrt(2)
    F = s.diag(1, 0)
    half = s.simplify(U * F * U.H)
    unread = s.diag(half[0, 0], half[1, 1])
    require(s.simplify(s.trace(F * U.H * half * U)) == 1 and
            s.simplify(s.trace(F * U.H * unread * U)) == s.Rational(1, 2), "Phase control failed")
    # Independent boundary-of-boundary calculation for the three-owner field control.
    D = s.Matrix([[1, 0, -1], [-1, 1, 0], [0, -1, 1]])
    C = s.ones(3, 1)
    require(D * C == s.zeros(3, 1), "Face does not close")
    E, B, step = s.Matrix([1, 0, 0]), s.zeros(1, 1), s.Rational(1, 3)
    before = D * E
    for _ in range(3):
        B = B - step * C.T * E
        E = E + step * C * B
        require(D * E == before, "Source-free field changes enclosed charge")
    require(E != s.Matrix([1, 0, 0]), "Field control is inactive")
    return {"native_column_count": 147, "native_repair_isometry": shape,
            "strict_descent_input_pairs": [[0, 2], [2, 0]], "load_charge_joint_rank": 1,
            "native_births": heralds, "peer_matrix_units": 98,
            "intermediate_measurements_or_resets": 0,
            "exchange_acceptances_by_peer": exchange,
            "half_exchange_acceptance": "1/2", "inverse_half_exchange_intact_unread": ["1", "1/2"],
            "complete_instrument_orientations": 2, "retained_instrument_outcomes": [0, 1, "refused"],
            "source_free_field_steps": 3, "source_free_divergence_unchanged": True,
            "source_free_seams_changed": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = (HERE / "data/instrument.json").read_bytes()
    receipt = json.loads(raw)
    headline = evaluate(receipt)
    failures = []
    changed = json.loads(raw)
    for row in changed["columns"]:
        if row["operation"] == "repair" and row["input"] == [5, 4]:
            row["terms"] = [{"left": 4, "right": 5, "changeThirds": 3, "coin": None,
                             "collar": None, "amplitudeHalves": 2}]
    try:
        evaluate(changed)
    except ValueError:
        failures.append("quiet full exchange rejected")
    changed = json.loads(raw)
    changed["instruments"][0]["branches"].pop(1)
    try:
        evaluate(changed)
    except ValueError:
        failures.append("missing positive-weight herald rejected")
    require(len(failures) == 2, "Failure control did not trigger")
    headline.update({"instrument_sha256": sha256(raw).hexdigest(), "failure_controls": failures,
                     "status": "retrospective exact source/instrument replay; no prospective or upstream mark claim"})
    text = json.dumps(headline, indent=2, sort_keys=True) + "\n"
    target = HERE / "data/headline.json"
    if args.write:
        target.write_text(text)
        print("Wrote the bounded charged-single headline.")
    else:
        require(target.read_text() == text, "Saved headline differs")
        print("Verified 147 native columns, four complete birth heralds and 98 coherent-peer matrix units.")
        print("Charged-single local acceptance: 1. Withhold: 0. Distinguishable exchange: 0. Half exchange: 1/2.")


if __name__ == "__main__":
    main()
