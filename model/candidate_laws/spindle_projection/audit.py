"""Check the first two forecasts with the native forward contact operations."""

from argparse import ArgumentParser
from pathlib import Path
import numpy as np
from model.candidate_laws.unison_loom import connection
from . import ahead, replay, travel


def direct(info, tape, signs, law):
    """Use the first signs as observations. Stop before drawing any second sign."""
    cls = replay.loom.Loom if law == "loom" else replay.spindle.Spindle

    class Probe(cls):
        def read(self, ask):
            if self.report == 0:
                np.testing.assert_array_equal(ask, signs[0] != 0)
                view = replay.TEST[self.basis[ask]]
                self.word[ask] = (
                    replay.update(self.word[ask], view, signs[0, ask])
                    if law == "projection"
                    else travel.BASE
                )
            else:
                self.p = (
                    abs((replay.TEST[self.basis].conj() * self.word).sum(axis=1)) ** 2
                )

    h = Probe(info, 3, None)
    mesh = connection.Mesh(info)
    codes = travel.sphere._codes(info).reshape(h.n, -1, 3)
    for k in (0, 1):
        a = codes[
            h.order[:, 0], k, [info["partners"][i].index(j) for i, j in h.order]
        ].astype(int)
        f = np.empty(len(a))
        f[h.idx] = a // 3 % 3 - a // 27
        turn = h.turns(tape["lo"][k], tape["hi"][k])
        if k == 0:
            links = turn.copy()
        h.report = k
        h.interact(codes[:, k], turn, links, f)
        if k == 0:
            links, _ = mesh.step(links, np.zeros_like(links), f)
    return h.p


def check(packets):
    info, tape, _ = packets["projection"]
    grid = travel.reader.layout(info)
    codes = travel.two_codes(grid, info)
    d = tape["lo"][:2] - tape["hi"][:2]
    one = travel.first(grid, codes[0], d[0])
    two = travel.second(grid, one, codes[1], d[1])
    star = ahead.stars(grid)
    ask, last = ahead.branches(star, one.load)
    index = ((d[1, star.edges] > 0) == star.lower) @ np.array([4, 2, 1])
    i = np.arange(len(index))
    target = star.sites[:, 0]
    np.testing.assert_array_equal(ask[i, index], two.read[target])
    np.testing.assert_array_equal(star.sites[i, last[i, index]], two.origin[target])
    selected = two.read & (one.route.hops[two.origin] > 0)
    errors = []
    primary = None
    for arm, packet in packets.items():
        signs = packet[2]
        mode = "loom" if arm == "loom" else "spindle"
        words = travel.memory(one, signs[0], mode)
        row = travel.observations(one, two, words, signs, mode)
        p = row["retained" if arm == "projection" else "reset"]
        expected = direct(*packet, arm)[selected]
        np.testing.assert_allclose(p, expected, rtol=0, atol=1.0e-10)
        errors.append(float(abs(p - expected).max(initial=0)))
        if arm == "projection":
            neg = row["negative"]
            primary = (expected[neg], row["y"][neg])
    return int(selected.sum()), len(target), errors, primary


def tail(prob, observed):
    """Diagnostic conditional on the settings, added after seeing the count."""
    law = np.ones(1)
    for p in prob:
        law = np.convolve(law, [1 - p, p])
    return dict(
        observed=int(observed),
        expected=float(prob.sum()),
        sd=float(np.sqrt(prob @ (1 - prob))),
        lower=float(law[: observed + 1].sum()),
        upper=float(law[observed:].sum()),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    checks = [check(replay.matched(opt.root, k)[1]) for k in replay.KEYS]
    n, sites, errors, sample = zip(*checks, strict=True)
    print(sum(n), sum(sites), np.max(errors, axis=0))
    prob, y = (np.concatenate(col) for col in zip(*sample, strict=True))
    print(tail(prob, y.sum()))
