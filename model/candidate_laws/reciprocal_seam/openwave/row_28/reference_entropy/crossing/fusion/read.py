"""A single signed statistic bounds the total SU(3) log dimension after local fusion."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from mpmath import iv

from model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy.crossing import (
    measure as pair,
)

op = pair.opening
HERE = Path(__file__).resolve().parent
SLOPE = "1.283"
TAILS = 3


def certify_frame():
    """Use the actual projectors in the cyclotomic field. The second bra has reversed indices."""
    j = op.j
    gens, _ = j.turns()
    perm, coeff = pair.weights()
    proj = [gens[i][0].to_list() for i in perm]
    for a, b, c, d in np.ndindex((3,) * 4):
        row = sum((p[a][b] * p[d][c] for p in proj), j.FIELD.zero)
        # mean |vec(P_i)><vec(P_i)| = P/3 + (Sym-P)/30 + Anti/6.
        ident = int((a, b) == (c, d))
        swap = int((a, b) == (d, c))
        trace = int(a == b and c == d)
        assert row * 5 == j.FIELD(6 * trace + 6 * ident - 4 * swap)
    # Signed contrast uses only corrected bits, never sharp readings.
    l1 = sum(abs(op.real(x)) for v in coeff for x in v) / 6
    assert (l1 / 2**53).b < iv.mpf("1e-12").a
    return coeff


def factor(slope):
    b = iv.ln(8)
    d = b - iv.ln(3)
    return b * (1 / d + 5 / (d + slope * 21 / 20) + 3 / (d + slope * 5 / 4)) / 9


def contrast(data, coeff):
    assert np.all(
        (0 <= data[..., 2]) & (data[..., 2] <= data[..., 0]) & (data[..., 0] > 0)
    )
    d, v = op.statistic(data, coeff)
    corrected = d - iv.sqrt(v * iv.ln(100 * TAILS) / 2) - iv.mpf("1e-12")
    k = corrected * 15 / 2
    floor = iv.ln(3) - iv.mpf(SLOPE) * (1 - k)
    pixel = iv.mpf("1.6309682414") / 4
    assert floor.a > pixel.b
    return dict(
        trials=int(data[..., 0].sum()),
        D=op.enclose(d),
        V=op.enclose(v),
        K_lower=op.enclose(k),
        log_dimension_lower=op.enclose(floor),
        excess_over_pixel_lower=op.enclose(floor - pixel),
        count_ratio_upper=op.enclose(pixel / floor),
    )


def subset(data):
    panel = pair.PANEL.read_bytes()
    assert sha256(panel).hexdigest() == pair.PANEL_HASH
    panel = json.loads(panel)
    assert panel["manifest_sha256"] == op.MANIFEST
    rows = []
    for batch in panel["by_receiver_load"].values():
        c = np.array(batch["counts"]).reshape(2, 24, 24, 2)
        block = np.zeros_like(data)
        block[..., [0, 2]] = c
        rows.append(block)
    # Preserve chart and both receiver-load strata for the known sample.
    chosen = sum(rows)
    assert chosen[..., 0].sum() == 586603
    return np.concatenate(rows), data - chosen


def record():
    iv.dps = 40
    data, summary = op.counts()
    data[..., 1] = 0
    chosen, other = subset(data)
    coeff = certify_frame()
    value = factor(iv.mpf(SLOPE))
    assert value.b < 1 and iv.ln(3).b < iv.mpf(SLOPE).a
    assert factor(iv.mpf("1.2829845117")).a > 1 > factor(iv.mpf("1.2829845118")).b
    all_panels = dict(
        full=np.concatenate([chosen, other]), known_load=chosen, complement=other
    )
    assert len(all_panels) == TAILS
    return dict(
        release=summary["release"],
        manifest_sha256=op.MANIFEST,
        rows_sha256=summary["rows_sha256"],
        counts_sha256=op.COUNTS,
        subgroup_sha256=pair.PANEL_HASH,
        scale="billionths, enclosures of one-sided endpoints and intermediate numbers",
        slope=SLOPE,
        schur_test=op.enclose(value),
        tails=TAILS,
        samples={key: contrast(panel, coeff) for key, panel in all_panels.items()},
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
