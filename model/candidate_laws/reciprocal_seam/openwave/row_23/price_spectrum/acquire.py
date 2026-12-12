"""Read the prices by direct seam and face updates. No spectral decomposition here."""

import argparse
from itertools import product
import json
import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..pair_response import measure as native
from .design import AGES, HERE, PAIRS, READ, UNIT


def location_readings():
    """Check the collar multiplicity and both conditional transition counts."""
    rows = []
    for term in repair_terms(6, 0):
        x, y = term.left, term.right
        assert 4 * abs(term.amplitude) ** 2 == 1 and {x, y} == {4, 5}
        assert term.flux == 3 * int(x == 4)
        # Include every possible immediate partner at the next primary service.
        for z in range(7):
            for a, b in ((x, z), (z, x), (y, z), (z, y)):
                (quiet,) = repair_terms(a, b, term.flux)
                assert (quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (
                    a,
                    b,
                    term.flux,
                    1,
                )
        (resting,) = repair_terms(x, y, term.flux)
        booked = swap_term(x, y, term.flux)
        rows.append(
            list(map(int, [*term.collar, term.flux, x, y, resting.left, booked.left]))
        )
    return sorted(rows)


def collect(mounted):
    f, pairs, meta = native.preparation(
        native.LDC.resolve(), native.MANIFEST if mounted else None
    )
    assert tuple(p["owners"] for p in pairs) == PAIRS
    assert [p["displacement"] for p in pairs] == [3] * 3
    assert [p["loads"] for p in pairs] == [(2, 0)] * 3
    chart = f.chart
    r = chart.seams.tolist().index(list(READ))
    C = chart.C.toarray().astype(float)
    A = chart.area.astype(float)
    G = f.Gm.toarray().astype(float)
    assert G[r, 52] == 1 and G[r, 56] == -1 and C.shape == (105, 27)
    positions = location_readings()
    assert len(positions) == 4 and [v[2] for v in positions].count(3) == 2
    bits = list(product((0, 1), repeat=3))
    banks = []
    for reader in (1, 5):
        q = CHARGE_THIRDS[reader]
        colours = [0, 2, 4, 5, 6, 7, 8, 9, 12, 13, 14, 15][: 9 - q]
        rho = np.zeros(80)
        rho[[1, 10, 25]] = -3
        rho[56] = q
        rho[colours] = 1
        assert rho.sum() == 0
        background = G @ f.potential(rho)
        np.testing.assert_allclose(G.T @ background, rho, atol=1e-12)
        np.testing.assert_allclose(C.T @ background, 0, atol=1e-12)
        E = np.tile(background[:, None], (1, 8))
        for p, b in zip(pairs, np.array(bits).T, strict=True):
            E[p["seam"]] += 3 * b
        B = np.zeros((len(A), 8))

        def conserved(e):
            return (
                (e * e).sum(0)
                + ((A[:, None] * B) * B).sum(0)
                - (e * (C @ B)).sum(0) / 3
            )

        start = conserved(E)
        bank = []
        for age in range(max(AGES) + 1):
            if age in AGES:
                np.testing.assert_allclose(conserved(E), start, rtol=0, atol=3e-10)
                after = E.copy()
                for k, x in enumerate(E[r]):
                    term = swap_term(4, reader, x)
                    assert (term.left, term.right, term.amplitude) == (reader, 4, 1)
                    after[r, k] = term.flux
                # Squared-field variances cancel in each translation.
                electric = (after[r] ** 2 - E[r] ** 2) / 18
                total = (conserved(after) - conserved(E)) / 18
                values = np.array([E[r], electric, total]).T
                bank.append(np.rint(UNIT * values).astype(np.int64).tolist())
            B -= (C.T @ E) / (3 * A[:, None])
            E += (C @ B) / 3
        banks.append(dict(reader=reader, q=q, colour_owners=colours, counts=bank))
    return dict(
        release=meta["release"],
        level=meta["level"],
        seed=meta["seed"],
        manifest_sha256=meta["manifest_sha256"],
        archive_sha256=meta["archive_sha256"],
        ldc_sha256=meta["ldc_sha256"],
        pairs=PAIRS,
        receiver=READ,
        location=positions,
        bits=bits,
        unit=UNIT,
        ages=AGES,
        banks=banks,
        design_sha256=native.sha(HERE / "DESIGN.md"),
        appointments_sha256=native.sha(HERE / "design.py"),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    options = ap.parse_args()
    data = collect(not options.archive_only)
    path = HERE / "records.json"
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    if options.write:
        with path.open("x") as fp:
            fp.write(raw)
    check = json.loads(path.read_bytes())
    replay = json.loads(raw)
    for a, b in zip(check["banks"], replay["banks"], strict=True):
        np.testing.assert_allclose(a.pop("counts"), b.pop("counts"), atol=1, rtol=0)
    assert check == replay
    print("Verified all prices and address comparisons.")
