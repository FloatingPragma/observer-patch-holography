"""Contact conversion of two neutral packets and its three matched controls."""

from math import hypot, sin

from ...dynamics import RATE, Sector
from ...research.free_records.box import cli
from ...research.tie_code.study import Q
from ..local_energy import binding

START = 157
A, B = (4, 1, 2, 3, 5), (1, 2, 3, 5, 4)
ARMS = {"LC": A + B, "LU": A + A, "UC": B + B, "UU": B + A}


def visit(edge, word):
    x, y = edge
    a, b = word[4:6]
    h = Sector([edge], {x: a, y: b}, [0])
    v = h.evolve(1)
    before = h.work(h.launch(), (0,))
    after = h.work(v, (0,))
    signed = Q[b] - Q[a]
    assert list(h.fluxes) == ([(0,), (signed,)] if a != b else [(0,)])
    changed = float(sum(abs(z) ** 2 for z, (e,) in zip(v, h.fluxes, strict=True) if e))
    drop = before["exchange"] - after["exchange"]
    assert abs(drop - after["field"]) < 1e-13
    return dict(
        word="".join(map(str, word)),
        transfer_thirds=signed,
        charged_probability=changed,
        odd_initial=(1 - before["swap_means"][0]) / 2,
        odd_terminal=(1 - after["swap_means"][0]) / 2,
        field_gain=after["field"],
        exchange_drop=drop,
        turn_on=before["exchange"],
        turn_off=-after["exchange"],
    )


def read(mounted=False):
    data = binding.apparatus(mounted)
    ids = data["sites"][START : START + 10]
    active = [i - START for i in data["layers"][0] if -1 <= i - START <= 9]
    assert active == [4]
    arms = {k: visit(tuple(ids[4:6]), w) for k, w in ARMS.items()}
    cal = arms["LU"]
    chi = (
        2
        * RATE
        * (cal["odd_initial"] - cal["odd_terminal"])
        / (9 * cal["charged_probability"])
    )
    w = hypot(RATE, 8 * chi)
    expected = (RATE * sin(w) / w) ** 2
    assert abs(expected - arms["LC"]["charged_probability"]) < 1e-13
    assert abs(0.5 - 8 * chi * expected / RATE - arms["LC"]["odd_terminal"]) < 1e-13
    contrast = sum(
        s * arms[k]["field_gain"] for k, s in zip(ARMS, (1, -1, -1, 1), strict=True)
    )
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        start=START,
        owners=ids,
        active=active,
        arms=arms,
        inferred_coefficient=chi,
        predicted_LC=expected,
        field_contrast=contrast,
    )


if __name__ == "__main__":
    cli(read, __file__)
