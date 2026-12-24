"""Sanity checks on the unchanged shared-probe rule. Run next to check.py."""

from itertools import product
from hashlib import sha256
from .law import network as net, run, opening, service, weight, HERE


def versions():
    # The k-th occurrence of i in the schedule commits local version k until stop.
    # Home 0's first response goes to 1. Neither input of home 1's v2
    # depends on the inbox, and a legal ordering can even put it before 0's v1.
    start = opening(20, 321)
    logs = []
    for order in (0, 1, 2):
        pages, books, path, clocks = run(0, start, order)
        assert (
            books[1][0][1][1][net.levels()[0][0].across[1].tolist().index(0)][0]
            == pages[0, 1]
        )
        assert clocks[1][:4] == [1, 2, 3, 4]
        assert set(books[1][0]) == {1} and 0 in books[1][1]
        send = path.index(0)
        tick = path.index(1, path.index(1) + 1)
        logs.append((send, tick))
        print("order", order, "work indices 0.v1 and 1.v2", send, tick)
    assert logs[0][0] < logs[0][1] and logs[1][0] > logs[1][1]
    # Perturb a single first comparison in a calibration trial. The difference
    # is invisible in 1's own first two commits and visible at its local seal.
    trials = []
    for u in (0, 8):
        trial = ((0, ((1, u), *start[0][1][1:])), *start[1:])
        pages, books, _, _ = run(0, trial, 1)
        trials.append((pages[0, 1], books[1][0][1]))
    assert trials[0][0].w == 1 and trials[1][0].w == -1
    assert trials[0][1][0][:2] == trials[1][1][0][:2]
    assert trials[0][1] != trials[1][1]
    print(
        "0.v1 flips, 1.v1 and 1.v2 unchanged, 1.v4 distinguishes. Complete 0 seal in 1.v5."
    )


def mass(p, q, draws):
    # Weight in units of (1,sqrt(5))/40^3. Use all three physical endpoints.
    a, b = 1, 0
    digit = 0
    for slot, (peer, setting, u) in enumerate(
        zip((1, 5, 2), (q, 4, 5), draws, strict=True)
    ):
        page = service(0, 0, peer, p, setting, u)
        if slot == 0 and page.w < 0:
            return 0, 0
        digit = 2 * digit + int(page.x > 0)
        r, s = weight(setting, u)
        a, b = a * r + 5 * b * s, a * s + b * r
        p = net.pole(setting, page.w)
    return (a, b) if digit < 5 else (0, 0)


def effects():
    # E = 5P_0/8 and F = 5P_2/8. Verify the two individual events
    # by summing raw trajectories before using any projector formula.
    assert net.levels()[0][0].across[0].tolist() == [1, 5, 2]
    assert 2 not in net.frames.R[0] and net.opp[0] != 2
    for p, q in product(net.ports, (0, 2)):
        a, b = map(sum, zip(*(mass(p, q, u) for u in product(net.ports, repeat=3))))
        if p == q or p == net.opp[q]:
            assert (a, b) == (40000 if p == q else 0, 0)
        else:
            assert (a, b) == (20000, 4000 * net.side(p, q))
    # Use only integer comparisons. sqrt((1-1/sqrt(5))/2) < 3/5
    # because 1/sqrt(5) > 7/25. Two distinct initial axes compete for mass.
    assert 25**2 > 5 * 7**2 and 5 + 5 > 8
    print(
        "41,472 probe triples checked. The two separate events give 5/8 of P0 and P2."
    )
    print("Joint effect fits under I. Common first-axis budget needs 10/8 > 1.")


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    repo = HERE.parents[2]
    for doc in ("FRAME", "SCORECARD", "REQUIREMENTS"):
        print(
            doc,
            sha256((repo / f"model/candidate_laws/{doc}.md").read_bytes()).hexdigest(),
        )
    assert net.native.certify() == (7200, 2880)
    print("Installed codes and matched half-link tests: 7200, 2880")
    versions()
    effects()


if __name__ == "__main__":
    main()
