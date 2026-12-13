"""Two alternating contacts. Check the exact field directions and cycle return."""

from ...research.free_records.box import cli
from ...source import check_chart
from . import contact, invariant, reach

TIPS = ((10, 11), (10, 13))


def read(mounted=False):
    info = check_chart(mounted)
    chart, _, k, _ = reach.matrices()
    # For a unit launch on a tip, K e and K² e are minus the first
    # difference, and the second difference minus twice the first.
    first = k[:, [chart.index[t] for t in TIPS]]
    paths = first.row_join(k * first)
    rows = list(paths.T.rref()[1])
    assert len(rows) == 4
    minor = paths[rows, :]
    assert minor.det() != 0
    # Full rank even if the receiver records every other difference only.
    p = invariant.PRIME
    impulse = invariant.responses(chart, TIPS[0], p, 4 * invariant.DIM - 2)
    y = impulse[chart.index[invariant.HOME]]
    det = invariant.hankel_det(
        [(a + b) % p for a, b in zip(y[::2], y[1::2], strict=True)], p
    )
    assert det
    # Both ends read the same H_A. Use the sign between 10 and 11
    # with two vacancies and no label record.
    i = contact.NAMES.index("strict")
    repeated = contact.run("echo", [1, 1])
    changed = contact.run("echo", [1, 2])
    start = repeated[-1]["dressed_A"][i]
    end = changed[-1]["dressed_A"][i]
    assert abs(start - 1 / 24) < 1e-13
    assert abs(start - changed[0]["dressed_A"][i]) < 1e-13
    return dict(
        manifest=info["manifest_sha256"],
        tips=[list(x) for x in TIPS],
        rows=[list(chart.seams[i]) for i in rows],
        k_and_k2=[[str(x) for x in row] for row in minor.tolist()],
        determinant=str(minor.det()),
        prime=p,
        two_step_receiver=list(invariant.HOME),
        two_step_determinant=det,
        repeated_A=start,
        alternating_A=end,
        gain=end - start,
    )


if __name__ == "__main__":
    cli(read, __file__)
