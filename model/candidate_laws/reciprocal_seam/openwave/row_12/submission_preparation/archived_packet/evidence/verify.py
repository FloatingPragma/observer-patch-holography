"""Independent full-branch check of the finite electric-character comparison."""

from __future__ import annotations

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Scientific verification requires Python assertions; omit -O and PYTHONOPTIMIZE.")


def digest(raw):
    return sha256(raw).hexdigest()


def complex_matrix(raw):
    values = np.asarray(raw, float)
    dimension = int(np.sqrt(values.size // 2))
    assert 2 * dimension * dimension == values.size
    return (values[0::2] + 1j * values[1::2]).reshape(dimension, dimension)


def run(oph_root, ldc_root, receipt_dir, write=False):
    sys.path.insert(0, str(oph_root))
    from model.executable_model.carrier import CELL_SEAMS

    receipt = json.loads((receipt_dir / "receipt.json").read_text())
    for path, expected in receipt["sources"]["sha256"].items():
        assert digest((ldc_root / path).read_bytes()) == expected, path
    assert [list(e) for e in CELL_SEAMS] == receipt["carrier"]["edges"]
    compressed = (receipt_dir / "branches.json.gz").read_bytes()
    raw = gzip.decompress(compressed)
    assert digest(compressed) == receipt["branchArtifact"]["compressedSha256"]
    assert digest(raw) == receipt["branchArtifact"]["uncompressedSha256"]
    branches = json.loads(raw)["records"]
    panels = {r["id"]: r for r in receipt["records"]}
    quotient_checks = 0
    for panel in panels.values():
        route = panel['circuit']
        if route['coupling'] != 'native' or route['stock'] not in (1,2,3):
            continue
        witness = route['coarsening']
        partner = {2,3,4}
        assert witness['partnerPorts'] == sorted(partner)
        assert witness['partnerInternalEdges'] == [[2,3],[2,4],[3,4]]
        owner = lambda v: 'partner' if v in partner else str(v)
        charges = {}
        for v, stock in enumerate(route['stocks']):
            charges[owner(v)] = charges.get(owner(v),0)+receipt['nativeChargeThirds'][stock]
        assert charges == witness['quotientChargeThirds']
        assert charges['0'] == 1 and charges['partner'] == -1
        assert all(q == 0 for v,q in charges.items() if v not in ('0','partner'))
        loop = receipt['carrier']['loop']
        cycle = [int([a,b] in loop)-int([b,a] in loop) for a,b in CELL_SEAMS]
        for path_record in witness['allIntegralReferenceCirculationsCoveredModulo3']:
            j = path_record['circulationMod3']
            values = [f+j*c for f,c in zip(route['base'],cycle)]
            divergence = {v:0 for v in charges}
            support = set()
            for (a,b),value in zip(CELL_SEAMS,values):
                a,b = owner(a),owner(b)
                divergence[a] += value
                divergence[b] -= value
                if a != b and value % 3:
                    support.add((a,b))
                    support.add((b,a))
            assert divergence == charges
            path = path_record['fractionalSupportPath']
            assert path[0] == '0' and path[-1] == 'partner'
            assert all(pair in support for pair in zip(path,path[1:]))
            quotient_checks += 1
    p = np.diag([1.0, 0.0])
    e = np.array([[1.0, -1.0], [-1.0, 1.0]]) / 2
    maximum = 0.0
    count = 0
    for cohort in branches:
        panel = panels[cohort["id"]]
        r = cohort["referenceDim"]
        n, shift, theta = panel["n"], panel["circuit"]["shift"], panel["theta"]
        assert r == n + 6
        # Separate NumPy construction from the JS sparse-word assembly.
        source = np.zeros(r, complex)
        source[3:3+n] = np.exp(1j * theta * np.arange(n)) / np.sqrt(n)
        translated = np.zeros(r, complex)
        translated[3+shift:3+n+shift] = source[3:3+n]
        if panel["coherent"]:
            state = np.r_[source, translated] / np.sqrt(2)
            rho = np.outer(state, state.conj())
        else:
            rho = np.zeros((2*r, 2*r), complex)
            for j in range(n):
                state = np.zeros(2*r, complex)
                state[3+j] = state[r+3+j+shift] = 1 / np.sqrt(2*n)
                rho += np.outer(state, state.conj())
        assert np.max(np.abs(rho - complex_matrix(cohort["initialDensity"]))) < 2e-12
        alpha = 0 if cohort["quadrature"] == "real" else -np.pi/2
        analyzer = np.kron(np.eye(2) + (np.exp(-1j*alpha)-1)*p, np.eye(r))
        analyzed = analyzer @ rho @ analyzer.conj().T
        complete = np.zeros_like(rho)
        assert [b["outcome"] for b in cohort["branches"]] == [0, 1, "refused"]
        for branch in cohort["branches"]:
            outcome = branch["outcome"]
            if not panel["admitted"]:
                expected = analyzed if outcome == "refused" else np.zeros_like(rho)
            elif outcome == "refused":
                expected = np.zeros_like(rho)
            else:
                projector = np.kron(e if outcome == 0 else np.eye(2)-e, np.eye(r))
                expected = projector @ analyzed @ projector
            observed = complex_matrix(branch["density"])
            maximum = max(maximum, float(np.max(np.abs(observed-expected))))
            assert np.max(np.abs(observed-expected)) < 2e-12
            assert abs(np.trace(observed).real - branch["probability"]) < 2e-12
            assert np.linalg.eigvalsh(observed).min() > -2e-12
            assert branch["journal"][0]["operation"] == "commissioned-source"
            assert branch["journal"][-1]["outcome"] == outcome
            complete += observed
            count += 1
        assert abs(np.trace(complete).real-1) < 2e-12
        # An ignored local pointer reading preserves the complete field marginal.
        reduced = complete.reshape(2,r,2,r).trace(axis1=0,axis2=2)
        before = analyzed.reshape(2,r,2,r).trace(axis1=0,axis2=2)
        assert np.max(np.abs(reduced-before)) < 2e-12

    exact = []
    # Count overlaps on the unbounded integer lattice. No finite cyclic wrap occurs.
    z = sp.Symbol("z", nonzero=True)
    for n in (8,16):
        for shift in (-3,-1,0,1,3):
            overlap = sum(z**(j-(j+shift)) for j in range(n) if 0 <= j+shift < n) / n
            expected = sp.Rational(n-abs(shift),n)*z**(-shift)
            assert sp.cancel(overlap-expected) == 0
            # Evaluate the reserved complete electron cycle exactly, using z^3 = 1.
            root = -sp.Rational(1,2)+sp.I*sp.sqrt(3)/2
            value = sp.simplify(sp.expand_complex(expected.subs(z,root)))
            exact.append({"terms": n, "shift": shift, "overlap": str(expected),
                          "reservedValue": str(value)})
    assert count == receipt["counts"]["branches"] == 342
    for label in ("1","2","3"):
        assert receipt["decoder"]["inferred"][label]["frequency"] == 1
    assert receipt["decoder"]["inferred"]["5"]["frequency"] == -3
    result = {"allChecksPassed": True, "independentImplementation": "NumPy complete Kraus maps and SymPy Laurent identity",
              "panels": len(panels), "completeBranches": count, "maximumMatrixResidual": maximum,
              "exactFiniteWindowIdentities": exact,
              "carrierIncidenceMatched": True, "sourceHashesMatched": True,
              "independentCoarsenedEndpointChecks": quotient_checks,
              "rawBranchesSha256": digest(raw), "receiptSha256": digest((receipt_dir/"receipt.json").read_bytes())}
    target = receipt_dir / "verification.json"
    if write:
        target.write_text(json.dumps(result, indent=2)+"\n")
    else:
        archived = json.loads(target.read_text())
        assert result == archived, "Independent result differs from the retained verification receipt."
    print(json.dumps({k:v for k,v in result.items() if k != "exactFiniteWindowIdentities"}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("oph_root", type=Path)
    parser.add_argument("ldc_root", type=Path)
    parser.add_argument("--receipt-dir", type=Path, default=HERE)
    parser.add_argument("--write", action="store_true", help="Regenerate the verification receipt explicitly.")
    args = parser.parse_args()
    run(args.oph_root.resolve(), args.ldc_root.resolve(), args.receipt_dir.resolve(), args.write)
