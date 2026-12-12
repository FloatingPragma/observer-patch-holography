"""The primary material plus electric comparison on an untouched nested cut."""

from hashlib import sha256
import json
from math import comb

from mpmath import iv
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_04.flux_phase import (
    joint_sign_effects,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy.measure import (
    enclose,
)
from .acquire import HERE, routes

PANEL = HERE / "panel.json"
DIGEST = "f6d0d2b119f0bf0372c4a16f1243ded7a432c7f64e8682c50f181a5ce1918857"


def native(left):
    """Two strict terms and their shared, factored-out private coin."""
    assert left in (0, 6)
    right = 6 - left
    terms = repair_terms(left, right)
    base = CHARGE_THIRDS[left], CHARGE_THIRDS[right]
    labels, effects = joint_sign_effects(base, CHARGE_THIRDS)
    x = [(a, 9 - a, CHARGE_THIRDS[a] - base[0]) for a in (4, 5)]
    assert len(terms) == 4
    coeff = sp.zeros(2, 2)
    for term in terms:
        coin, collar = term.collar
        assert collar == 2 * (left // 3 - 1)
        k = x.index((term.left, term.right, term.flux))
        coeff[coin, k] += term.amplitude
    assert coeff.rank() == 1 and coeff.H * coeff == sp.Matrix([[1, -1], [-1, 1]]) / 2
    assert (
        len(set(a for a, b, f in x))
        == len(set(b for a, b, f in x))
        == len(set(f for a, b, f in x))
        == 2
    )
    # The connected, Gauss-preserving X test is different from either side's charge.
    at = [labels.index(row) for row in x]
    cross = effects["X"]["opposite"].extract(at, at)
    assert cross == coeff.H * coeff
    electric = sp.diag(1, 0)
    assert cross * electric != electric * cross
    return x


def audit(data):
    """Predict the electric comparison before checking paired signs and settled charges."""
    cut = data["cut"]
    quiet, count, missing, refused = cut["boundary_status"]
    assert count == len(cut["strict"]) and missing == 0
    assert count + 2 * cut["interior_births"] == cut["strict_endpoints"]
    assert len({z for u, v, *_ in cut["strict"] for z in (u, v)}) == 2 * count
    code = {a: native(3 * a) for a in (0, 2)}
    n_double = 0
    inward_bits = []
    moved = 0
    flux = 0
    for u, v, a, b, i, j, f, g in cut["strict"]:
        assert a + b == 2 and f == -g
        # Independent decoders from each of the two link copies.
        inside = next(k for k, t in enumerate(code[a]) if t[2] == f)
        outside = next(k for k, t in enumerate(code[b]) if t[2] == g)
        assert inside + outside == 1
        assert i == -3 * inside and j == -3 * outside
        n_double += a == 2
        inward_bits.append(inside)
        moved += f != 0
        flux += f
    k = sum(inward_bits)
    assert flux == 3 * (n_double - k)
    # Retain every charge pattern, including the sharp no-change outcomes.
    table = [comb(count, t) for t in range(count + 1)]
    d = 2**count
    assert sum(table) == d
    tot = count * iv.ln(2)
    hidden = sum(iv.mpf(n) * iv.ln(n) / d for n in table)
    tail = 2 * sum(table[: min(k, count - k) + 1])
    # A pair of equal aggregate charge with different readable link words.
    i, j = map(inward_bits.index, (0, 1))
    assert 0 < k < count and table[k] > 1

    def reading(position, bit):
        u, v, a, b, *_ = cut["strict"][position]
        return [u, v, code[a][bit][2], code[b][1 - bit][2]]

    actual = [reading(i, 0), reading(j, 1)]
    alternative = [reading(i, 1), reading(j, 0)]
    assert sum(e[2] for e in actual) == sum(e[2] for e in alternative)
    assert all(
        a[2] == -a[3] and b[2] == -b[3] and abs(a[2] - b[2]) == 3
        for a, b in zip(actual, alternative, strict=True)
    )
    return dict(
        owners=cut["owners"],
        original_singles=cut["original_singles"],
        interior_births=cut["interior_births"],
        enrolled=quiet + count,
        abstentions=refused,
        crossing_births=count,
        inside_doubles=n_double,
        shot=dict(
            nonzero_shifts=moved,
            negative_inside=k,
            sum_flux_thirds=flux,
            same_total_words=str(table[k]),
            two_sided_iid_fair_tail_billionths=enclose(iv.mpf(tail) / d),
            same_total_control=dict(archived=actual, other=alternative),
            recovered_bits_sha256=sha256(bytes(inward_bits)).hexdigest(),
        ),
        dimensions=dict(
            support=str(d), full_flux_block=1, total_flux_sectors=count + 1
        ),
        nats_billionths=dict(
            whole=enclose(tot),
            per_enrolled_link=enclose(tot / (quiet + count)),
            per_carrier_side=enclose(tot / (quiet + count + refused)),
            given_all_fluxes=[0, 0],
            total_flux_shannon=enclose(tot - hidden),
            given_total_flux=enclose(hidden),
        ),
    )


def record():
    iv.dps = 50
    raw = PANEL.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert data["release"] == routes.RELEASE
    assert all(
        routes.LEVELS[name] == digest for name, digest in data["manifests"].items()
    )
    return dict(
        release=routes.RELEASE,
        manifests=data["manifests"],
        panel_sha256=DIGEST,
        **audit(data),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
