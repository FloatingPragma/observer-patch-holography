"""Score signed setting banks and verify the receipt against pinned inputs."""
import argparse
from collections import deque
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from hashlib import sha256
import itertools
import json
from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
AXES = ("I", "X", "Q", "Z")
SIGNS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
REPLAY_TOL = 1e-10
NATIVE_GAP = "unresolved: no calibrated two-bay dressed reader on the registered field"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def settings():
    return list(itertools.product(AXES[1:], repeat=2))


def coefficients(protocol):
    """Expand W using Gaussian integers before taking exact rational traces."""
    vector = protocol["witness"]["vector"]
    norm = protocol["witness"]["norm_squared"]
    require(sum(x*x + y*y for x, y in vector) == norm, "witness vector norm")
    labels = {
        "I": ((0, 0, 0), (1, 1, 0)), "X": ((0, 1, 0), (1, 0, 0)),
        "Q": ((0, 1, 1), (1, 0, 3)), "Z": ((0, 0, 0), (1, 1, 2)),
    }
    out = {}
    for x, y in itertools.product(AXES, repeat=2):
        numerator = 0
        for c, a, angle_x in labels[x]:
            for d, b, angle_y in labels[y]:
                u, v = vector[2 * a + d]
                s, t = vector[2 * c + b]
                real, imag = u*s + v*t, v*s - u*t
                numerator += (real, -imag, -real, imag)[(angle_x + angle_y) % 4]
        out[x + y] = Fraction(numerator, 4 * norm)
    require(out["II"] == Fraction(1, 4), "witness constant")
    return out


def bank(term):
    a, b = term
    return (a if a != "I" else "Z") + (b if b != "I" else "Z")


def sign_for(term, sa, sb):
    return (sa if term[0] != "I" else 1) * (sb if term[1] != "I" else 1)


def expected_score(rows, coeffs):
    validate_probabilities(rows)
    return coeffs["II"] + sum(
        c * sum(sign_for(term, a, b) * Fraction(str(p)) for p, (a, b) in zip(rows[bank(term)], SIGNS))
        for term, c in coeffs.items() if term != "II"
    )


def validate_probabilities(rows):
    require(set(rows) == {a + b for a, b in settings()}, "nine probability settings")
    for row in rows.values():
        require(len(row) == 4 and all(-1e-12 <= p <= 1 + 1e-12 for p in row)
                and abs(sum(row) - 1) < 1e-12, "four normalized probabilities")


def check_replay_table(candidate, replay):
    validate_probabilities(candidate)
    validate_probabilities(replay)
    require(all(abs(a - b) < REPLAY_TOL for key in replay for a, b in zip(candidate[key], replay[key])),
            "joint pointer data differ from replay")


def allowance(protocol):
    with localcontext() as ctx:
        ctx.prec = 48
        n = protocol["counts"]["attempted_per_setting"]
        alpha = Decimal(protocol["counts"]["alpha"])
        epsilon = (2 * (30 / alpha).ln() / n).sqrt()
        # Round upwards at 12 decimal places. The extra 1e-40 covers
        # Decimal's correctly rounded elementary operations at precision 48.
        return Fraction((epsilon + Decimal("1e-40")).quantize(Decimal("1e-12"), rounding=ROUND_CEILING))


def prospective(protocol, rows):
    coeffs = coefficients(protocol)
    mass = sum(abs(c) for term, c in coeffs.items() if term != "II")
    w = expected_score(rows, coeffs)
    statistical = mass * allowance(protocol)
    return {
        "epsilon_rounded_up": float(allowance(protocol)), "coefficient_l1": float(mass),
        "statistical_allowance": float(statistical), "expected_w": float(w),
        "expected_w_plus_allowance": float(w + statistical),
        "required_record_estimate_below_ideal": float(-statistical),
        "actual_delta_cal": None,
        "ideal_delta_cal": 0, "count_score_delta_num": 0,
    }


def count_score(protocol, record, protocol_hash):
    """Score only the signed count banks. Incomplete signs are worst-cased."""
    require(record["protocol_sha256"] == protocol_hash, "record protocol digest")
    rows = record["rows"]
    coeffs = coefficients(protocol)
    require(list(rows) == [a + b for a, b in settings()], "nine ordered record settings")
    budget = protocol["counts"]["attempted_per_setting"]
    for row in rows.values():
        require(set(row) == {"attempted", "counts", "refused", "invalid"}, "record bank fields")
        require(len(row["counts"]) == 4, "four complement counts")
        require(all(type(x) is int and x >= 0 for x in [*row["counts"], row["refused"], row["invalid"]]),
                "nonnegative integer outcomes")
        require(row["attempted"] == sum(row["counts"]) + row["refused"] + row["invalid"] == budget,
                "every attempted preparation accounted for")
    estimate, loss = coeffs["II"], Fraction(0)
    for term, c in coeffs.items():
        if term == "II":
            continue
        row = rows[bank(term)]
        signed = sum(sign_for(term, *signs) * n for signs, n in zip(SIGNS, row["counts"]))
        estimate += c * Fraction(signed, budget)
        loss += abs(c) * Fraction(row["refused"] + row["invalid"], budget)
    statistical = sum(abs(c) for term, c in coeffs.items() if term != "II") * allowance(protocol)
    upper = estimate + loss + statistical
    return {"signed_estimate_with_missing_zero": float(estimate), "worst_case_loss": float(loss),
            "statistical_allowance": float(statistical), "ideal_upper": float(upper),
            "ideal_margin_below_zero": float(-upper), "ideal_upper_exact": str(upper),
            "statistical_decision_if_ideal_qualified_code": "pass" if upper < 0 else "inconclusive"}


def join_trials(protocol, trials, protocol_hash):
    """Join independently logged terminal signs by trial ID and local count."""
    require(trials["protocol_sha256"] == protocol_hash, "trial protocol digest")
    count = trials["D"]
    require(type(count) is int and count >= 0, "terminal record count")
    ids = []
    for side in ("A", "B"):
        bank_rows = trials[side]
        by_id = {row["id"]: row for row in bank_rows}
        require(len(by_id) == len(bank_rows), "duplicate trial ID")
        ids.append(by_id)
    n = protocol["counts"]["attempted_per_setting"]
    require(all(bank.keys() == set(range(9 * n)) for bank in ids), "complete attempted trial IDs")
    rows = {a + b: {"attempted": n, "counts": [0]*4, "refused": 0, "invalid": 0} for a, b in settings()}
    for k in range(9*n):
        a, b = [bank_rows[k] for bank_rows in ids]
        label = a["axis"] + b["axis"]
        require(a["count"] == b["count"] == count and label == protocol["counts"]["settings"][k // n],
                "setting or local record count")
        signs = a["sign"], b["sign"]
        require(all((type(x) is int and x in (1, -1)) or x in ("refused", "invalid") for x in signs),
                "pointer sign")
        if "invalid" in signs:
            rows[label]["invalid"] += 1
        elif "refused" in signs:
            rows[label]["refused"] += 1
        else:
            rows[label]["counts"][SIGNS.index(signs)] += 1
    return {"protocol_sha256": protocol_hash, "rows": rows}


def control_draw(protocol, expected, protocol_hash):
    import numpy as np

    validate_probabilities(expected)
    info = protocol["counts"]
    rng = np.random.Generator(np.random.PCG64(info["control_seed"]))
    rows = {}
    for x, y in settings():
        key = x + y
        cumulative = np.cumsum(expected[key])
        cumulative[-1] = 1
        n = info["attempted_per_setting"]
        outcomes = np.searchsorted(cumulative, rng.random(n), side="right")
        rows[key] = {"attempted": n, "counts": np.bincount(outcomes, minlength=4).tolist(),
                     "refused": 0, "invalid": 0}
    return {"producer": "PCG64 inverse-CDF control from the expected tables", "protocol_sha256": protocol_hash,
            "rows": rows}


def native_verdict(result):
    require(result["native_records"] is None, "unexpected native acquisition")
    return "no eligible combination" if not result["cohort"]["eligible"] else NATIVE_GAP


def git(root, *args):
    return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()


def check_protocol(protocol):
    require(protocol["counts"]["settings"] == [a+b for a, b in settings()], "settings order")
    require(protocol["counts"]["outcome_order"] == ["++", "+-", "-+", "--"], "outcome order")
    require(protocol["counts"]["attempted_total"] == 9 * protocol["counts"]["attempted_per_setting"],
            "count budget")
    require(protocol["witness"]["coefficients"] == {k: str(v) for k, v in coefficients(protocol).items()},
            "frozen coefficients")


def check_source(root, protocol):
    check_protocol(protocol)
    require(git(root, "rev-parse", "HEAD") == protocol["pins"]["collider"], "Collider revision")
    for filename, hash_ in protocol["source_sha256"].items():
        require(digest(root / filename) == hash_, f"source digest {filename}")
    for level in (1, 3, 4):
        path = root / f"docs/data/evidence/checks/registered_manifest_level{level}.json"
        source = json.loads(path.read_bytes())
        require(source["seed"] == protocol["seed"] and source["release"] == protocol["release"],
                "registered manifest")


def freeze_commit(path):
    root = Path(git(HERE, "rev-parse", "--show-toplevel"))
    require(path.resolve() == HERE / "protocol.json", "use the owning committed protocol")
    rel = str(path.resolve().relative_to(root))
    sha = git(root, "log", "-1", "--diff-filter=A", "--format=%H", "--", rel)
    protocol = json.loads(path.read_bytes())
    require(len(sha) == 40 and git(root, "rev-parse", sha + "^") == protocol["pins"]["oph_base"],
            "freeze commit and its upstream parent")
    frozen = subprocess.check_output(["git", "-C", str(root), "show", f"{sha}:{rel}"])
    require(frozen == path.read_bytes(), "protocol drift since freeze")
    for filename in ("study.py", "pointer.py", "verify.py"):
        owned = path.resolve().with_name(filename)
        saved = subprocess.check_output(
            ["git", "-C", str(root), "show", f"{sha}:{owned.relative_to(root)}"])
        require(saved == owned.read_bytes(), f"frozen computation drift {filename}")
    return sha


def source_versions():
    import numpy as np
    import scipy

    return {"node": subprocess.check_output(["node", "--version"], text=True).strip(),
            "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}


def raw_selector(source):
    """Use BFS on the exported enrolled darts, including bridge removal."""
    n = source["owners"]
    adj = [{source["peers"][3 * o + s] for s in range(3) if source["enrolled"][3 * o + s]}
           for o in range(n)]

    def hops(start, without=()):
        d = {start: 0}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v not in d and {u, v} != without:
                    d[v] = d[u] + 1
                    queue.append(v)
        return d

    enrolled = hops(0)
    eligible = []
    for birth in source["births"]:
        a, b = sorted(birth["owners"])
        if a in enrolled and b in hops(a, {a, b}):
            eligible.append((a, b))
    neighbors = {u: hops(u) for birth in eligible for u in birth}
    matching = [(min(neighbors[u][v] for u in a for v in b), a, b)
                for a, b in itertools.combinations(sorted(eligible), 2) if set(a).isdisjoint(b)]
    return len(matching), min(matching, default=None)


def export(root, directory, levels):
    subprocess.run(["node", str(root.resolve() / "science/pair_field/export_pairs.mjs"), str(directory),
                    *map(str, levels), "--seed", "2026120113"], check=True, stdout=subprocess.DEVNULL)


def verify_receipt(root, receipt, protocol, protocol_sha, freeze):
    from pointer import pointer_tables
    from study import Cohort, pilot

    held = receipt["held"]
    require(receipt["protocol_sha256"] == held["protocol_sha256"] == protocol_sha, "receipt protocol digest")
    require(held["freeze_commit"] == freeze, "held freeze commit")
    require(receipt["coefficients"] == {key: str(c) for key, c in coefficients(protocol).items()},
            "exact coefficient receipt")
    require(held["level"] == 4, "held level")
    require(held["native_verdict"] == native_verdict(held), "native verdict")
    with TemporaryDirectory(prefix="oph-two-pair-verify-") as tmp:
        data = Path(tmp)
        export(root, data, [1, 3, 4])
        replay_pilot = pilot(root, data, protocol)
        compare_values(receipt["pilot"], replay_pilot, "pilot")
        path = data / "pairs_L4.json"
        require(held["export_sha256"] == digest(path), "held export digest")
        source = json.loads(path.read_bytes())
        cohort = Cohort(root, path, 4)
        number, selected = raw_selector(source)
        require(held["cohort"]["eligible"] == number, "eligible denominator")
        require(held["cohort"]["total"] == len(cohort.pairs) * (len(cohort.pairs) - 1) // 2, "total denominator")
        require(held["cohort"]["births"] == len(cohort.pairs), "birth denominator")
        if selected is None:
            return held["native_verdict"]
        hops, a, b = selected
        addresses = [birth["owners"] for birth in cohort.pairs]
        i, j = addresses.index(a), addresses.index(b)
        for k, label in ((i, "A"), (j, "B")):
            compare_values(held["cohort"][label], cohort.describe(k), label)
        n = min(cohort.tips[i], cohort.tips[j])
        require((held["cohort"]["D"], held["cohort"]["hops"], held["cohort"]["spectators"])
                == (n, hops, len(cohort.pairs) - 2), "held selection, records and spectator count")
        for key, suppress in [("prediction", False), ("mutual_phase_off", True)]:
            tables = pointer_tables(cohort, i, j, n, suppress=suppress)
            data = held[key]
            check_replay_table(data["expected_settings"], tables)
            score = float(expected_score(tables, coefficients(protocol)))
            require(abs(data["w"] - score) < REPLAY_TOL, "held witness score")
            rho_min, ppt_min = inversions(tables)
            require(abs(rho_min - data["rho_min"]) < REPLAY_TOL and abs(ppt_min - data["ppt_min"]) < REPLAY_TOL,
                    "held tomography diagnostics")
            require(rho_min > -REPLAY_TOL and data["pointer_max_difference"] < REPLAY_TOL,
                    "held probability cross-check")
            if suppress:
                require(score >= -REPLAY_TOL and ppt_min >= -REPLAY_TOL, "held causal control")
        tables = held["prediction"]["expected_settings"]
        compare_values(held["prospective"], prospective(protocol, tables), "prospective bound")
        record = held["statistical_control"]
        score = count_score(protocol, record, protocol_sha)
        require(record == control_draw(protocol, tables, protocol_sha), "statistical control draw")
        require(score == held["statistical_control_score"], "statistical control score")
    return held["native_verdict"]


def inversions(rows):
    """Invert the complete recorded averages on the Pauli basis."""
    import numpy as np

    basis = {
        "I": np.eye(2), "X": np.fliplr(np.eye(2)), "Q": np.array([[0, 1j], [-1j, 0]]),
        "Z": np.diag([1, -1]),
    }
    rho = sum(
        np.kron(basis[x], basis[y]) *
        (1 if x == y == "I" else sum(sign_for(x + y, *signs) * p
                                     for signs, p in zip(SIGNS, rows[bank(x + y)])))
        for x, y in itertools.product(AXES, repeat=2)
    ) / 4
    t_b = np.block([[rho[2*a:2*a+2, 2*b:2*b+2].T for b in range(2)] for a in range(2)])
    return np.linalg.eigvalsh(rho)[0], np.linalg.eigvalsh(t_b)[0]


def compare_values(a, b, label):
    """Compare replay outputs across floating libraries and JSON tuples."""
    if isinstance(b, dict):
        require(isinstance(a, dict) and a.keys() == b.keys(), label)
        for k in b:
            compare_values(a[k], b[k], f"{label}.{k}")
    elif isinstance(b, (tuple, list)):
        require(isinstance(a, (list, tuple)) and len(a) == len(b), label)
        for x, y in zip(a, b):
            compare_values(x, y, label)
    elif isinstance(b, float):
        require(type(a) in (float, int) and abs(a - b) < REPLAY_TOL, label)
    else:
        require(a == b, label)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc-root", type=Path)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--receipt", type=Path)
    target.add_argument("--score-banks", type=Path)
    target.add_argument("--score-trials", type=Path)
    args = parser.parse_args()
    protocol_path = HERE / "protocol.json"
    protocol = json.loads(protocol_path.read_bytes())
    check_protocol(protocol)
    hash_ = digest(protocol_path)
    if args.score_banks or args.score_trials:
        records = json.loads((args.score_banks or args.score_trials).read_bytes())
        if args.score_trials:
            records = join_trials(protocol, records, hash_)
        print(json.dumps(count_score(protocol, records, hash_), indent=2))
        return
    if args.ldc_root is None:
        parser.error("--receipt requires --ldc-root")
    check_source(args.ldc_root, protocol)
    verdict = verify_receipt(args.ldc_root, json.loads(args.receipt.read_bytes()), protocol,
                             digest(protocol_path), freeze_commit(protocol_path))
    print(verdict)


if __name__ == "__main__":
    main()
