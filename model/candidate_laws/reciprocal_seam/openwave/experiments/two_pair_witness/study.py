"""Reconstruct the encoded two-birth Gaussian prediction from the pinned export."""
import argparse
import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from verify import coefficients, digest, expected_score, require, settings

HERE = Path(__file__).resolve().parent
BITS = np.array(list(itertools.product((0, 1), repeat=2)))
H, KAPPA = 1 / 3, 18
TOL = 1e-10
AXES = {
    "X": np.array([[0, 1], [1, 0]]),
    "Q": np.array([[0, 1j], [-1j, 0]]),
    "Z": np.diag([1, -1]),
}


def collider(root, name):
    """Load a pinned source module without shadowing OPH's model package."""
    folder = root / "science/pair_field"
    # validate.py imports chart and model as top-level scripts. Keep that
    # source check in its own interpreter, using pointer.oscillator_check.
    spec = importlib.util.spec_from_file_location("ldc_pair_" + name, folder / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Cohort:
    def __init__(self, root, export, level):
        self.root = root
        self.chart_code = collider(root, "chart")
        source = json.loads(export.read_bytes())
        require(
            (source["schema"], source["level"], source["seed"])
            == ("ldc.pair-field.wiring.v1", level, "2026120113"),
            "export release",
        )
        self.chart = self.chart_code.build_chart(source)
        self.pairs = sorted(self.chart_code.strict_pairs(source, self.chart), key=lambda p: p["owners"])
        require(len(self.pairs) == source["counts"]["strict"] == {1: 3, 3: 61, 4: 218}[level],
                "full birth denominator")
        self.terms = {key: value["terms"] for key, value in source["strictWrite"].items()}
        for p in self.pairs:
            for end in (0, 1):
                journal = self.chart_code.journal(self.chart, p["owners"][end])
                require(journal["tip"] == p["tips"][end], "journal tip")
                if end == 0:
                    require(journal["shells"].tolist() == p["shells"], "journal shells")
            require(self.chart.owner_index[list(p["owners"])].min() >= 0, "spectator outside chart")
        self.seams = np.array([p["seam"] for p in self.pairs])
        self.signs = np.array([p["displacement"] for p in self.pairs])
        self.tips = [p["tips"][0] for p in self.pairs]
        self.kicks = np.zeros((self.chart.S, len(self.pairs)))
        self.kicks[self.seams, np.arange(len(self.pairs))] = self.signs

    def choose(self):
        eligible = [i for i, seam in enumerate(self.seams) if not self.chart.bridge[seam]]
        owners = sorted({o for i in eligible for o in self.pairs[i]["owners"]})
        if len(eligible) < 2:
            return 0, None
        distances = dict(zip(owners, self.chart_code.owner_hops(self.chart, owners)))
        candidates = []
        for i, j in itertools.combinations(eligible, 2):
            a, b = [self.pairs[k]["owners"] for k in (i, j)]
            if set(a).isdisjoint(b):
                distance = min(distances[u][self.chart.owner_index[v]] for u in a for v in b)
                candidates.append((int(distance), i, j))
        return len(candidates), min(candidates, default=None)

    def describe(self, i):
        p = self.pairs[i]
        return {key: value for key, value in p.items() if key != "shells"} | {
            "reading_owner": p["owners"][0],
            "stored_dart_sign": 1,
            "bridge": bool(self.chart.bridge[p["seam"]]),
            "terms": self.terms[p["orientation"]],
        }


class Gaussian:
    """Normal-mode route. The diagonal of the integrated phase matrix is 2Θ."""
    def __init__(self, cohort):
        c = cohort.chart
        k = c.C.toarray() / np.sqrt(c.area)
        w, vectors = eigh(k.T @ k, driver="evd")
        require(abs(w[0]) < 1e-10 and w[1] > 1e-10 and H**2 * w[-1] < 4,
                "stable vacuum with one uniform mode")
        w, vectors = w[1:], vectors[:, 1:]
        projections = (k @ vectors).T @ cohort.kicks
        omega = np.sqrt(w * (1 - H**2 * w / 4))
        self.angles = 2 * np.arcsin(H * np.sqrt(w) / 2)
        self.weights = projections / np.sqrt(2 * KAPPA * w * omega)[:, None]
        radiative = projections / np.sqrt(w)[:, None]
        self.static = (H / KAPPA) * (cohort.kicks.T @ cohort.kicks - radiative.T @ radiative)

    def at(self, n, rows):
        a = n * self.angles
        f = self.weights
        return (
            ((2 * np.sin(a / 2)**2)[:, None] * f[:, rows]).T @ f,
            n * self.static[rows] + (2 * np.sin(a)[:, None] * f[:, rows]).T @ f,
        )


def reduce_pair(gram, phase, i, j, *, unread=True, suppress=False, explicit=False):
    """Field trace in basis 00,01,10,11, with the column index a bra."""
    delta = BITS[:, None, :] - BITS[None, :, :]
    block = gram[:, [i, j]]
    damping = np.einsum("...i,ij,...j->...", delta, block, delta)
    self_phase = phase[0, i] * BITS[:, 0] / 2 + phase[1, j] * BITS[:, 1] / 2
    if not suppress:
        self_phase += phase[0, j] * BITS.prod(axis=1)
    rho = np.exp(-damping - 1j * (self_phase[:, None] - self_phase[None, :])) / 4
    if unread:
        spectators = np.delete(phase, [i, j], axis=1)
        if explicit:
            require(spectators.shape[1] == 1, "one spectator in explicit trace")
            rho = sum(rho * np.exp(-1j * delta @ (spectators @ [word])) / 2 for word in (0, 1))
        else:
            rho *= np.prod((1 + np.exp(-1j * (delta @ spectators))) / 2, axis=-1)
    require(np.max(abs(rho - rho.conj().T)) < TOL and abs(np.trace(rho) - 1) < TOL,
            "Hermitian normalized density")
    require(np.linalg.eigvalsh(rho)[0] > -TOL, "positive density")
    return rho


def transpose_b(rho):
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def tables(rho):
    identity = np.eye(2)
    return {
        a + b: [float(np.trace(rho @ np.kron(identity + s * AXES[a], identity + t * AXES[b])).real / 4)
                for s, t in itertools.product((1, -1), repeat=2)]
        for a, b in settings()
    }


def diagnostics(rho, protocol):
    result = tables(rho)
    # Independent trace with W reconstructed from the integer vector.
    r = np.array([complex(x, y) for x, y in protocol["witness"]["vector"]])
    w = np.vdot(r, transpose_b(rho) @ r).real / np.vdot(r, r).real
    require(abs(w - float(expected_score(result, coefficients(protocol)))) < TOL, "record score vs trace")
    return {"expected_settings": result, "w": float(w),
            "ppt_min": float(np.linalg.eigvalsh(transpose_b(rho))[0]),
            "rho_min": float(np.linalg.eigvalsh(rho)[0])}


def pilot_census(cohort, gaussian):
    pairs = list(itertools.combinations(range(len(cohort.pairs)), 2))
    by_count = {}
    for i, j in pairs:
        by_count.setdefault(min(cohort.tips[i], cohort.tips[j]), []).append((i, j))
    result = {"total": len(pairs), "alone": 0, "unread": 0, "mutual_off_alone": 0, "mutual_off_unread": 0}
    for n, combinations in by_count.items():
        gram, phase = gaussian.at(n, slice(None))
        for i, j in combinations:
            for key, unread, suppress in (("alone", False, False), ("unread", True, False),
                                           ("mutual_off_alone", False, True), ("mutual_off_unread", True, True)):
                rho = reduce_pair(gram[[i, j]], phase[[i, j]], i, j, unread=unread, suppress=suppress)
                result[key] += int(np.linalg.eigvalsh(transpose_b(rho))[0] < -1e-8)
    return result


def compare(cohort, gaussian, i, j, n, protocol, *, suppress=False, unread=True):
    from pointer import pointer_tables, table_distance

    gram, phase = gaussian.at(n, [i, j])
    rho = reduce_pair(gram, phase, i, j, unread=unread, suppress=suppress)
    result = diagnostics(rho, protocol)
    independent = pointer_tables(cohort, i, j, n, suppress=suppress, unread=unread)
    result["pointer_max_difference"] = table_distance(result["expected_settings"], independent)
    require(result["pointer_max_difference"] < TOL, "independent pointer probabilities")
    return result, independent


def fixtures(protocol):
    r = np.array([complex(x, y) for x, y in protocol["witness"]["vector"]])
    witness = transpose_b(np.outer(r, r.conj()) / np.vdot(r, r))
    _, v = np.linalg.eigh(witness)
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    product = np.array([1, 0, 0, 0])
    result = {key: diagnostics(np.outer(psi, psi.conj()), protocol)
              for key, psi in (("product", product), ("W_sensitive", v[:, 0]), ("Bell", bell))}
    require(result["product"]["w"] >= 0 and result["W_sensitive"]["w"] < -.1
            and abs(result["Bell"]["ppt_min"] + .5) < TOL, "supplied instrument fixtures")
    return {key: {k: v for k, v in data.items() if k != "expected_settings"} for key, data in result.items()}


def pilot(root, data, protocol):
    from pointer import geometry_controls, oscillator_check, source_bay_check, table_distance
    from verify import check_replay_table

    results = {}
    for level in (1, 3):
        path = data / f"pairs_L{level}.json"
        require(digest(path) == protocol["export_sha256"][str(level)], "pilot export digest")
        cohort = Cohort(root, path, level)
        gaussian = Gaussian(cohort)
        result = pilot_census(cohort, gaussian)
        require([result["alone"], result["unread"], result["mutual_off_alone"], result["mutual_off_unread"]]
                == {1: [1, 1, 0, 0], 3: [79, 49, 0, 0]}[level], "pilot denominator or census")
        addresses = [(1, 3), (10, 11)] if level == 1 else [(0, 256), (1, 3)]
        i, j = [[p["owners"] for p in cohort.pairs].index(endpoints) for endpoints in addresses]
        n = min(cohort.tips[i], cohort.tips[j])
        result.update(A=cohort.describe(i), B=cohort.describe(j), D=n)
        result["reference"], independent = compare(cohort, gaussian, i, j, n, protocol)
        result["alone_reference"], _ = compare(cohort, gaussian, i, j, n, protocol, unread=False)
        result["mutual_off"], _ = compare(cohort, gaussian, i, j, n, protocol, suppress=True)
        if level == 1:
            gram, phase = gaussian.at(n, [i, j])
            explicit = reduce_pair(gram, phase, i, j, explicit=True)
            result["explicit_spectator_max_difference"] = table_distance(tables(explicit), independent)
            require(n == 11 and abs(result["reference"]["ppt_min"] + .00830169) < 5e-9, "L1 anchor")
            require(result["explicit_spectator_max_difference"] < TOL, "explicit spectator trace")
        else:
            eligible, choice = cohort.choose()
            require(choice == (1, i, j) and n == 48, "L3 reference selector")
            result["eligible"] = eligible
            require(abs(result["reference"]["ppt_min"] + .05934296) < 5e-9
                    and abs(result["alone_reference"]["ppt_min"] + .09898184) < 5e-9
                    and abs(result["reference"]["w"] + .05934274769) < 5e-11
                    and abs(result["mutual_off"]["w"] - .05007294852) < 5e-11, "L3 anchors")
            flipped = {key: [row[k ^ (2 if key[0] == "Q" else 0)] for k in range(4)]
                       for key, row in independent.items()}
            for label, altered in (("quadrature", flipped),
                                   ("spectators", result["alone_reference"]["expected_settings"])):
                try:
                    check_replay_table(altered, independent)
                except ValueError:
                    result[label + "_mutation_max_difference"] = table_distance(altered, independent)
                else:
                    raise ValueError(f"{label} mutation survived")
            result["geometry"] = geometry_controls(cohort, i, j, n, protocol)
        results[str(level)] = result
    results["oscillator"] = oscillator_check(root)
    results["isolated_bay"] = source_bay_check(root)
    results["fixtures"] = fixtures(protocol)
    return results


def confirm(root, data, protocol, freeze, protocol_hash):
    from verify import control_draw, count_score, native_verdict, prospective, source_versions

    path = data / "pairs_L4.json"
    cohort = Cohort(root, path, 4)
    eligible, choice = cohort.choose()
    result = {"protocol_sha256": protocol_hash, "freeze_commit": freeze,
              "level": 4, "export_sha256": digest(path), "versions": source_versions(),
              "cohort": {"births": len(cohort.pairs), "total": len(cohort.pairs) * (len(cohort.pairs) - 1) // 2,
                         "eligible": eligible}, "native_records": None}
    if choice is None:
        return result | {"native_verdict": "no eligible combination"}
    distance, i, j = choice
    n = min(cohort.tips[i], cohort.tips[j])
    result["cohort"].update(A=cohort.describe(i), B=cohort.describe(j), hops=distance, D=n,
                            spectators=len(cohort.pairs) - 2)
    gaussian = Gaussian(cohort)
    result["prediction"], independent = compare(cohort, gaussian, i, j, n, protocol)
    result["prediction"]["expected_settings"] = independent
    result["mutual_phase_off"], _ = compare(cohort, gaussian, i, j, n, protocol, suppress=True)
    require(result["mutual_phase_off"]["ppt_min"] >= -TOL and result["mutual_phase_off"]["w"] >= -TOL,
            "held mutual-phase control")
    result["prospective"] = prospective(protocol, independent)
    result["statistical_control"] = control_draw(protocol, independent, protocol_hash)
    result["statistical_control_score"] = count_score(protocol, result["statistical_control"], protocol_hash)
    result["native_verdict"] = native_verdict(result)
    return result


def main():
    from verify import check_source, freeze_commit

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("pilot", "confirm"))
    parser.add_argument("--ldc-root", required=True, type=Path)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--protocol", type=Path, default=HERE / "protocol.json")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    protocol = json.loads(args.protocol.read_bytes())
    check_source(args.ldc_root, protocol)
    hash_ = digest(args.protocol)
    if args.stage == "pilot":
        result = {"protocol_sha256": hash_, "pilot": pilot(args.ldc_root, args.data, protocol)}
    else:
        freeze = freeze_commit(args.protocol)
        result = confirm(args.ldc_root, args.data, protocol, freeze, hash_)
    output = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        with args.output.open("x") as handle:
            handle.write(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
