"""Coherent histories of three strict births, with and without an unread c1 echo."""

import argparse
from functools import lru_cache
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations, product
import json
import math
from pathlib import Path
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
LDC = RER.parent / "large-defect-collider"
RUNS = HERE.parents[2] / "runs"
RELEASE = "20261203-electric-seams-v1"
MANIFEST = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations/level1/manifest.json"
)
FINGERPRINT = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
KAPPA = 18
HORIZON = 11
QUANTA = 10**12
W = np.array([1, -1 / math.sqrt(2), -1 / math.sqrt(2)])
J = np.eye(3) - np.outer(W, W)  # sign of the moved code ket absorbs the singlet minus


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def module(folder, name):
    spec = spec_from_file_location("strict_pair_" + name, folder / (name + ".py"))
    result = module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def preparation(ldc, manifest):
    kernel = ldc / "docs/LSS/engine/lss.wasm"
    lib = ldc / "science/pair_field"
    sources = [lib / "chart.py", lib / "model.py", lib / "export_pairs.mjs", kernel]
    known = json.loads(
        (HERE.parents[1] / "row_28/vacuum_balance/readings.json").read_text()
    )
    digests = {str(p.relative_to(ldc)): sha(p) for p in sources}
    assert digests == known["collider_sha256"]
    assert sha(RUNS / "manifest.json") == known["manifest_sha256"]
    paper = RUNS / "level1-seed2026120113.npz"
    assert sha(paper) == known["archive_sha256"]
    if manifest:
        assert sha(manifest) == FINGERPRINT
        register = json.loads(manifest.read_text())
        assert register["release"] == RELEASE
        assert register["files"]["level1/" + paper.name]["sha256"] == sha(paper)
    ch = module(lib, "chart")
    with tempfile.TemporaryDirectory() as job:
        wire = ch.load_wiring(1, job)
    chart = ch.build_chart(wire)
    pairs = ch.strict_pairs(wire, chart)
    assert len(pairs) == 3 and min(min(x["tips"]) for x in pairs) >= HORIZON
    with np.load(paper, allow_pickle=False) as data:
        rows = data["primary_rows"]
        np.testing.assert_array_equal(chart.peers, data["neighbors"])
        np.testing.assert_array_equal(chart.back, data["reverse"])
        np.testing.assert_array_equal(chart.enrolled, (rows[:, 4:7] >> 4) != 3)
        ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
        assert np.count_nonzero(rows[:, 4:7] >> 4 == 1) == 6
        for p in pairs:
            for a, t, v in zip(p["owners"], p["slots"], p["loads"], strict=True):
                entry = int(rows[a, 4 + t])
                assert (
                    entry >> 4 == 1 and entry & 3 == v and int(ranks[a, t]) == p["rank"]
                )
    # Restrict the five-word blank and strict echo to a private symmetric coin.
    for born in wire["strictWrite"].values():
        terms = born["terms"]
        raw = np.array([0.0] + [t["amplitudeHalves"] / 2 for t in terms])
        v = np.eye(5)[:, 0] - raw
        embed = np.zeros((5, 3))
        embed[0, 0] = 1
        for k, t in enumerate(terms, 1):
            embed[k, 1 + int(t["changeThirds"] != 0)] = raw[k] * math.sqrt(2)
        np.testing.assert_allclose(
            (np.eye(5) - np.outer(v, v)) @ embed, embed @ J, atol=1e-15
        )
    digest = {
        "release": RELEASE,
        "level": 1,
        "seed": int(wire["seed"]),
        "manifest_sha256": FINGERPRINT,
        "run_index_sha256": known["manifest_sha256"],
        "archive_sha256": sha(paper),
        "ldc_sha256": digests,
        "bay_census_sha256": sha(ldc / "docs/LSS/bay-census.js"),
        "design_sha256": sha(HERE / "DESIGN.md"),
        "pairs": pairs,
        "strict_columns": wire["strictWrite"],
    }
    return module(lib, "model").Field(chart), pairs, digest


def counter(x):
    return int(round(float(x) * QUANTA))


def detector(z):
    assert abs(z) <= 1 + 1e-12
    return [counter((1 + z.real) / 2), counter((1 + z.imag) / 2)]


class Instrument:
    def __init__(self, field, pairs):
        self.f = field
        self.pairs = pairs
        self.seams = [p["seam"] for p in pairs]
        self.kicks = np.column_stack(
            [field.kick(p["seam"], p["displacement"]) for p in pairs]
        )
        data = field.shares(self.kicks)
        assert (
            max(
                data["poisson_residual"],
                data["route_difference"],
                data["curl_of_coulomb"],
            )
            < 1e-10
        )
        self.coulomb = data["DG"]
        scale = (
            (field.Om - 0.5j * field.h * field.w)
            / field.w
            / np.sqrt(2 * KAPPA * field.Om)
        )
        self.alpha = scale[:, None] * data["c"]
        self.flux = field.classical(self.kicks, 2 * HORIZON, watch=self.seams)[0]
        self.turn = np.cumsum(
            self.kicks[self.seams].T @ self.flux * field.h / KAPPA, axis=0
        )

    @lru_cache(maxsize=None)
    def free(self, y, n):
        """W(-d) U^n W(d) in the dressed basis including the Coulomb phase."""
        amplitude = self.alpha @ np.array(y)
        static = self.coulomb @ np.array(y)
        rotation = np.exp(-1j * self.f.phi * n)
        theta = n * self.f.h * (static @ static) / (2 * KAPPA) - np.sum(
            abs(amplitude) ** 2 * rotation.imag
        )
        return np.exp(-1j * theta), (rotation - 1) * amplitude

    def path(self, x, y, t, s):
        u, v = self.free(tuple(x), t)
        uv, w = self.free(tuple(y), s)
        r = np.exp(-1j * self.f.phi * s) * v
        return u * uv * np.exp(1j * np.vdot(r, w).imag), w + r

    @staticmethod
    def inner(left, right):
        a, x = left
        b, y = right
        return (
            a.conjugate()
            * b
            * np.exp(-np.sum(abs(x - y) ** 2) / 2 + 1j * np.vdot(x, y).imag)
        )

    def isolated(self, k, n):
        selector = np.eye(3, dtype=int)[k]
        p, a = self.free(tuple(selector), n)
        return p.conjugate() * np.exp(-np.sum(abs(a) ** 2) / 2)

    def probe(self, roles, t, s, a):
        source, middle, receiver = roles
        history = {}
        for b, m, j in product(range(2), range(2), range(3)):
            x = [0] * 3
            x[source], x[middle], x[receiver] = a, m, b
            y = x.copy()
            y[middle] = int(j == 2)
            history[b, m, j] = self.path(x, y, t, s)
        overlaps = np.zeros((3, 2, 2), complex)
        for j, n, m in product(range(3), range(2), range(2)):
            overlaps[j, n, m] = self.inner(history[1, n, j], history[0, m, j]) / 2

        def interference(contact, phase=0, mark=False):
            amplitudes = contact[:, 1:] * np.array([1, np.exp(-1j * phase)])
            z = 0j
            for j, n, m in product(range(3), range(2), range(2)):
                if n == m or not mark:
                    z += (
                        overlaps[j, n, m]
                        * amplitudes[j, n].conjugate()
                        * amplitudes[j, m]
                    )
            return z

        def population(contact):
            answer = []
            for j in range(3):
                p = 0j
                for b, n, m in product(range(2), repeat=3):
                    p += (
                        contact[j, n + 1]
                        * contact[j, m + 1]
                        * self.inner(history[b, n, j], history[b, m, j])
                        / 4
                    )
                assert abs(p.imag) < 1e-11 and p.real >= -1e-11
                answer.append(p.real)
            assert abs(sum(answer) - 1) < 1e-11
            return answer

        naked = interference(np.eye(3))
        twice = interference(J @ J)
        marked = interference(J, mark=True)
        base = self.isolated(receiver, t + s) * np.exp(
            1j * a * self.turn[t + s - 1, source, receiver]
        )
        expected = base * (1 + np.exp(1j * self.turn[t + s - 1, middle, receiver])) / 2
        assert max(abs(naked - expected), abs(twice - naked)) < 1e-12
        pop = population(J)
        assert abs(pop[1] - pop[2]) < 1e-12
        isolated = self.isolated(middle, t) * np.exp(
            1j * a * self.turn[t - 1, source, middle]
        )
        moved = (
            1
            - (
                isolated * (1 + np.exp(1j * self.turn[t - 1, receiver, middle])) / 2
            ).real
        ) / 4
        assert abs(pop[2] - moved) < 1e-12
        record = {
            "echo": detector(interference(J)),
            "marked": detector(marked),
            "parked": detector(naked),
            "echo_twice": detector(twice),
            "M_echo_blank_kept_moved": list(map(counter, pop)),
            "M_parked_blank_kept_moved": list(map(counter, population(np.eye(3)))),
        }
        if a == 0:
            record.update(
                plus=detector(interference(J, math.pi / 2)),
                minus=detector(interference(J, -math.pi / 2)),
            )
        return record

    def measure(self):
        observations = []
        for order in permutations(range(3)):
            for s in (11, 6):
                for t in range(1, HORIZON + 1):
                    observations.append(
                        {
                            "AMB": list(order),
                            "t": t,
                            "s": s,
                            "A0": self.probe(order, t, s, 0),
                            "A1": self.probe(order, t, s, 1),
                        }
                    )
        return {
            "divisions": QUANTA,
            "first_tick_isolated": [detector(self.isolated(k, 1)) for k in range(3)],
            "one_source_field_by_tick_receiver_source": np.rint(self.flux * QUANTA)
            .astype(np.int64)
            .tolist(),
            "trials": observations,
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=LDC)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        raise SystemExit("Please enable assertions")
    field, pairs, data = preparation(
        opt.ldc.resolve(), None if opt.archive_only else opt.manifest
    )
    data.update(Instrument(field, pairs).measure())
    out = HERE / "readings.json"
    text = json.dumps(data, indent=1) + "\n"
    if opt.write:
        out.write_text(text)
    elif out.read_text() != text:
        raise SystemExit("Three-birth readings differ")
    print(len(data["trials"]), "held phase and quadrature settings")
