"""Energy on the same open ten-site path with eight stocks and two mobile vacancies."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import ceil, floor, gcd
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, eigh
from scipy.sparse import coo_matrix, csr_matrix, diags, kron
from scipy.sparse.linalg import eigsh

from .measure import fragment_vectors, profile, require, WORDS

HERE = Path(__file__).resolve().parent


def patterns(charged):
    for holes in combinations(range(10), 2):
        filled = [i for i in range(10) if i not in holes]
        for weak in permutations(filled, 2) if charged else combinations(filled, 2):
            yield tuple(
                0 if i in holes else (4 if charged and i == weak[1] else 5) if i in weak else 1
                for i in range(10)
            )


def partitions(word):
    """Occupied stocks on either side of any internal vacancy, in spatial order."""
    return [
        (word[:i], word[i + 1 :])
        for i, v in enumerate(word)
        if v == 0 and any(word[:i]) and any(word[i + 1 :])
    ]


def supports(charged):
    separated, balanced = [], []
    for word in patterns(charged):
        cuts = partitions(word)
        if cuts:
            separated.append(word)
        if any(
            a.count(1) == b.count(1) == 3
            and a.count(5) == 1
            and a.count(4) == 0
            and b.count(5) + b.count(4) == 1
            for a, b in cuts
        ):
            balanced.append(word)
    return separated, balanced


def colour_bases():
    _, _, pairs, _, _, _, primitive, _ = profile.make_registers(False)
    basis = primitive[:90, :5].toarray().astype(np.int64)
    frags, triples = fragment_vectors(pairs)
    singlet = frags[:, triples.index((0, 1, 2))].reshape(-1, 1)
    f = (singlet.T @ basis).ravel()
    pivot = next(i for i, a in enumerate(f) if a)
    vectors = []
    for i in range(5):
        if i != pivot:
            u = np.zeros(5, dtype=np.int64)
            g = gcd(int(f[i]), int(f[pivot]))
            u[i] = f[pivot] // g
            u[pivot] = -f[i] // g
            vectors.append(basis @ u)
    octets = np.stack(vectors, axis=1)
    require(
        not np.any(singlet.T @ octets) and np.linalg.matrix_rank(octets) == 4,
        "Incorrect local octet sector",
    )
    return {"all": basis, "singlets": singlet, "octets": octets}


def operator(words, basis):
    # With different species a full native exchange preserves the spatial
    # order of the six colour labels. On two colours it swaps adjacent ranks.
    locator = {w: i for i, w in enumerate(words)}
    colour_idx = {w: i for i, w in enumerate(WORDS)}
    gram = basis.T @ basis
    gco = coo_matrix(gram)
    weights = np.zeros((len(words), 5), dtype=np.int64)
    a, b, coeff = [], [], []
    for i, w in enumerate(words):
        charge = [-3 if v == 5 else int(v == 1) for v in w]
        field = np.cumsum(charge)[:-1]
        diagonal = int(field @ field)
        for site in range(9):
            left, right = w[site : site + 2]
            if left == right == 1:
                weights[i, w[:site].count(1)] += 1
            elif left != right:
                diagonal += 9
                dest = (*w[:site], right, left, *w[site + 2 :])
                j = locator.get(dest)
                if j is not None:
                    a.append(j)
                    b.append(i)
                    coeff.append(-9)
        a.append(i)
        b.append(i)
        coeff.append(diagonal)
    spatial = csr_matrix((coeff, (a, b)), shape=(len(words), len(words)), dtype=np.int64)
    integer = kron(spatial, gco, format="csr")
    transform = np.linalg.inv(cholesky(gram, lower=False))
    orth = kron(spatial, np.eye(len(gram)), format="csr")
    for rank in range(5):
        swapped = []
        for w in WORDS:
            s = (*w[:rank], w[rank + 1], w[rank], *w[rank + 2 :])
            swapped.append(colour_idx[s])
        cost = 9 * (gram - basis.T @ basis[swapped])
        diagonal = diags(weights[:, rank], dtype=np.int64)
        integer += kron(diagonal, cost, format="csr")
        orth += kron(diagonal, transform.T @ cost @ transform, format="csr")
    require((integer - integer.T).nnz == 0, "Asymmetric work comparison")
    return integer, orth, gram, transform


def trial_data(words, basis, saved):
    h, orth, gram, t = operator(words, basis)
    dimension = h.shape[0]
    if saved is None:
        rng = np.random.default_rng(13012026)
        if dimension < 150:
            _, v = eigh(orth.toarray(), subset_by_index=[0, 0])
        else:
            _, v = eigsh(orth, k=1, which="SA", tol=1e-10, v0=rng.normal(size=dimension))
        coefficients = v[:, 0].reshape(-1, len(gram)) @ t.T
        if coefficients.ravel()[np.argmax(abs(coefficients))] < 0:
            coefficients = -coefficients
        saved = np.rint(coefficients.ravel() * 1e7).astype(np.int64).tolist()
    z = np.array(saved, dtype=np.int64).reshape(-1, len(gram))
    require(len(z) == len(words) and max(abs(z.ravel())) < 1e9, "Different trial dimensions or scale")
    # These integer bounds also cover intermediate sparse sums on this finite pencil.
    require(
        max(np.asarray(abs(h).sum(axis=1)).ravel()) * int(np.max(abs(z))) < 2**62,
        "Unsafe numerator product",
    )
    hz = np.asarray(h @ z.ravel()).astype(object)
    norm = sum(int(a) * int(b) for a, b in zip(z.ravel(), (z @ gram).ravel()))
    ratio = Fraction(sum(int(a) * int(b) for a, b in zip(z.ravel(), hz)), 18 * norm)
    result = {
        "placements": len(words),
        "colour_dimension": len(gram),
        "basis_dimension": dimension,
        "trial_energy_fraction": str(ratio),
        "upper_energy_1e4": ceil(ratio * 10000),
    }
    return result, saved


def acquire(create):
    source = json.loads((HERE / "readings.json").read_bytes())
    ray_file = HERE / "mobile-rays.json.gz"
    rays = {} if create else json.loads(gzip.decompress(ray_file.read_bytes()))
    bases = colour_bases()
    report = {}
    for label in ["neutral", "charged"]:
        charged = label == "charged"
        unrestricted, specific = supports(charged)
        compact = source[label]["joined_line_energy_1e4"]
        # A terminal occupied-vacant bond and two charged exterior flux links.
        exterior = 5000 + (10000 if charged else 0)
        launches = [v + exterior for v in compact]
        if create:
            rays[label] = {}
        outputs = {}
        for name, words, basis in [
            ("any_separation", unrestricted, bases["all"]),
            ("two_triples", specific, bases["all"]),
            ("two_singlets", specific, bases["singlets"]),
            ("two_octets", specific, bases["octets"]),
        ]:
            old = None if create else rays[label][name]
            outputs[name], z = trial_data(words, basis, old)
            if create:
                rays[label][name] = z
        report[label] = {"launch_energy_1e4": launches, "trials": outputs}
    if create:
        ray_file.write_bytes(gzip.compress(json.dumps(rays, separators=(",", ":")).encode(), mtime=0))
    return {
        "release": source["release"],
        "manifest_sha256": source["manifest_sha256"],
        "protocol_sha256": sha256((HERE / "MOBILE.md").read_bytes()).hexdigest(),
        "integer_rays_sha256": sha256(ray_file.read_bytes()).hexdigest(),
        "path_owners": profile.rings.TARGET,
        "sources": report,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="search for and store integer trial rays")
    args = parser.parse_args()
    result = acquire(args.write)
    out = HERE / "mobile.json"
    if args.write:
        out.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(result == json.loads(out.read_bytes()), "Changed trial readings")
    for k, v in result["sources"].items():
        print(k, v["launch_energy_1e4"], {n: r["upper_energy_1e4"] for n, r in v["trials"].items()})
