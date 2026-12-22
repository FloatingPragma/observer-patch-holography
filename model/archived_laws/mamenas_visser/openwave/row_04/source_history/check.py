"""Verify archival body hashes and test the independent spectroscopy with a changed endpoint law."""
import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
FIRST = "2b09a4b32adf80fc0da71e1bde102c001009fdea"
EXTRACT = ["model/__init__.py", "model/candidate_laws/__init__.py",
           "model/candidate_laws/mamenas_visser/__init__.py",
           "model/candidate_laws/mamenas_visser/candidate.py",
           "model/executable_model/__init__.py", "model/executable_model/carrier.py",
           "model/executable_model/symmetry.py"]


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args])


def check_git(records):
    for rec in records:
        key = rec["commit"] + ":" + rec["path"]
        raw = git("show", key)
        if (hashlib.sha256(raw).hexdigest() != rec["sha256"] or
            git("rev-parse", key).decode().strip() != rec["git_blob"]):
            raise ValueError("archived source changed: " + key)


def check_web(items):
    query = """query($n:Int!){repository(owner:"FloatingPragma",name:"observer-patch-holography"){
      discussion(number:$n){body url createdAt lastEditedAt author{login}}}}"""
    for name, item in items.items():
        endpoint = item["api"]
        if endpoint.startswith("graphql:discussion:"):
            number = endpoint.rsplit(":", 1)[1]
            result = json.loads(subprocess.check_output(
                ["gh", "api", "graphql", "-f", "query=" + query, "-F", "n=" + number]))
            doc = result["data"]["repository"]["discussion"]
            author, created = doc["author"]["login"], doc["createdAt"]
            assert doc["lastEditedAt"] == item["last_edited_utc"]
        else:
            with urlopen(Request(endpoint, headers={"User-Agent": "OPH-source-history-check"}), timeout=15) as page:
                doc = json.load(page)
            author, created = doc["user"]["login"], doc["created_at"]
        assert author == item["author"] and created == item["created_utc"], name
        assert hashlib.sha256(doc["body"].encode("utf-8")).hexdigest() == item["body_sha256_utf8"], name


def ray(vector):
    v = np.zeros(6)
    v[:3] = vector / np.linalg.norm(vector)
    return np.outer(v, v)


def catalogue_matched_angle(contrast):
    squared = contrast * contrast
    return 3 * math.pi * squared * (squared - 2/3) / 8


def exchange_on_complement(donor, angle, occupied, swap):
    # Both operands must be perpendicular to this seam's calibration donor.
    q = occupied - donor
    minus = np.kron(q, q) @ ((np.eye(36) - swap) / 2)
    return np.eye(36) + np.expm1(1j * angle) * minus


def check_signed_catalogue(law):
    path = "model/experiments/mamenas_visser_defect_catalogue/catalogue.json"
    stored = json.loads(git("show", FIRST + ":" + path))["phase_transfer"]["cohorts"]
    edge, contrast = (0, 1), math.sqrt(2/3)
    x, y = law.port_vectors()[0][list(edge)]
    donor = ray(x + y)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    gamma, delta = law.cell_seam_terms(edge)
    _, modes = np.linalg.eigh((1j * contrast * gamma + contrast**2 * delta)[:3, :3])
    zero, upper = [np.pad(v, (0, 3)) for v in modes[:, 1:].T]
    meter = (zero + 1j * upper) / math.sqrt(2)
    kraus = law.pair_kraus(law.seam_kraus(edge, contrast))
    errors = {}
    for profile, angle in (("linear", math.pi * contrast / math.sqrt(2)),
                           ("matched", catalogue_matched_angle(contrast))):
        gates = {"restricted_exchange": exchange_on_complement(donor, angle, law.SECTORS[0], swap),
                 "pointer_phase": np.eye(36) + np.expm1(1j * angle) * np.kron(donor, donor)}
        for sign, cohort in zip((1, -1), stored, strict=True):
            wave = (zero + sign * upper) / math.sqrt(2)
            stock = np.kron(np.outer(wave, wave.conj()), law.SECTORS[0] / 3)
            expected = [cohort[k]["probability"] for k in ("source_quadrature", "receiver_quadrature")]
            for name, gate in gates.items():
                output = law.channel(kraus, gate @ stock @ gate.conj().T)
                readings = [np.vdot(meter, local @ meter).real for local in law.marginals(output)]
                errors.setdefault((profile, name), []).extend(abs(np.array(readings) - expected))
    for name in gates:
        assert max(errors["linear", name]) > 1e-3
        assert max(errors["matched", name]) < 1e-11


def finite_checks(law):
    vectors, _ = law.port_vectors()
    tau = law.SECTORS[0] / 3
    blank_other_sector = law.SECTORS[1] / 3
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    comparisons = 0
    oriented = [edge for a, b in law.LABELLING for edge in ((a, b), (b, a))]
    for a, b in oriented:
        donor = ray(vectors[a] + vectors[b])
        normal = ray(np.cross(vectors[a], vectors[b]))
        for contrast in (0, math.sqrt(2/3), math.sqrt(2)):
            angle = catalogue_matched_angle(contrast)
            change = exchange_on_complement(donor, angle, law.SECTORS[0], swap)
            assert np.allclose(change.conj().T @ change, np.eye(36), atol=2e-14)
            assert np.allclose(swap @ change, change @ swap, atol=2e-14)
            phase = np.eye(36) + np.expm1(1j * angle) * np.kron(donor, donor)
            for left, right in ((donor, tau), (tau, donor), (tau, tau),
                                (tau, blank_other_sector), (blank_other_sector, tau)):
                rho = np.kron(left, right)
                assert np.max(abs(change @ rho @ change.conj().T - rho)) < 2e-14
            for probe in (donor, normal, law.SECTORS[0] - donor - normal):
                for rho in (np.kron(probe, tau), np.kron(tau, probe)):
                    assert np.max(abs(phase @ rho @ phase.conj().T - rho)) < 2e-14
            comparisons += 1

    launch = ray(vectors[0] + vectors[1])
    rho = np.kron(launch, tau)
    active = math.sqrt(2)
    offending = []
    tested = {}
    for a, b in law.LABELLING:
        if 0 not in (a, b):
            continue
        donor = ray(vectors[a] + vectors[b])
        overlap = np.trace(launch @ donor).real
        change = exchange_on_complement(donor, catalogue_matched_angle(active), law.SECTORS[0], swap)
        # These five sorted physical edges all start at port zero.
        assert a == 0
        kraus = law.pair_kraus(law.seam_kraus((a, b), active))
        control = law.channel(kraus, change @ rho @ change.conj().T)
        original = law.channel(kraus, rho)
        def readings(pair):
            return [(1 + np.trace(m @ m).real) / 2 for m in law.marginals(pair)]
        assert np.allclose(readings(original), [1, 2/3])
        probabilities = readings(control)
        assert np.allclose(probabilities, [(7 - overlap + 3*overlap**2)/9,
                                          (7 - 2*overlap + overlap**2)/9], atol=1e-14)
        # A controlled phase preserves both calibration axes on a single
        # contact. It can entangle the released off-axis excitation with a host.
        control_phase = np.eye(36) - 2*np.kron(donor, donor)
        after_phase = law.channel(kraus, control_phase @ rho @ control_phase.conj().T)
        assert np.allclose(readings(after_phase), [1 - 8*overlap*(1-overlap)/9, 2/3], atol=1e-14)
        if b in (5, 7):
            assert abs(readings(after_phase)[0] - (31-math.sqrt(5))/36) < 1e-14
        if probabilities[0] < 5/6 and probabilities[1] < 5/6:
            offending.append((a, b))
        tested[(a, b)] = probabilities
    assert offending == [(0, 10), (0, 11)]
    for e in offending:
        expected = [float(Fraction(37, 48)), float(Fraction(35, 48))]
        assert np.allclose(tested[e], expected, rtol=0, atol=1e-14)
    assert Fraction(2 * len(offending), 60) * Fraction(1, 3) == Fraction(1, 45)
    return comparisons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--online", action="store_true", help="also read the public GitHub issue and discussion bodies")
    args = parser.parse_args()
    m = json.loads((HERE / "sources.json").read_text())
    check_git(m["git_records"])
    if args.online:
        check_web(m["author_and_thread_records"])
    with TemporaryDirectory() as folder:
        root = Path(folder)
        for name in EXTRACT:
            target = root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(git("show", FIRST + ":" + name))
        sys.path.insert(0, str(root))
        from model.candidate_laws.mamenas_visser import candidate as law
        assert Path(law.__file__).is_relative_to(root)
        cases = finite_checks(law)
        check_signed_catalogue(law)
    print(f"{len(m['git_records'])} historical Git blobs and {cases} oriented contrast cases verified.")
    if args.online:
        print(f"{len(m['author_and_thread_records'])} dated public bodies verified against their SHA-256 values.")
    print("A localized donor on (0,1), then active (0,10): native 1 and 2/3, alternative 37/48 and 35/48.")
    print("At least 1/45 of first appointments under this source give that exact alternative obstruction.")
    print("A pointer-basis preserving phase gives (31-sqrt(5))/36 at home on an active (0,5) contact.")
    print("Both matched profiles reproduce the four original catalogue probabilities; both linear profiles fail.")


if __name__ == "__main__":
    main()
