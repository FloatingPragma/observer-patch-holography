"""A concealed-location test on measured closing, opening average and loop channels."""

from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np
from scipy.special import expit

from ...unison_loom import balance
from . import read


def compare(info, tape, pre, rows):
    C = balance.loops(info, balance.design(info)[0])
    B = C * (2 / abs(C).sum(0))
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    F = tape["close"] - (tape["lo"] + tape["hi"]) / 2 + z @ B.T

    def test(data, both, mask):
        # Neither location at the intervening cut nor transfer gain is an input.
        t, e, q, start, g = (data[k][mask] for k in ("t", "e", "q", "start", "g"))
        a = expit(g * np.log(4)) - 0.5
        weight = np.zeros_like(F)
        if both:
            weight[t, e] = q * a / 2
            weight[t + 1, e] = -q * a / 2
            offset = (start.astype(float) + data["end"][mask]) / 2
            rate = 0.25
        else:
            weight[t, e] = q * a
            offset = start
            rate = 0.125
        noise = 6 * (weight * weight).sum() + 39 / 25 * ((weight @ B) ** 2).sum()
        observed = (weight * F).sum() + a @ (offset - 0.5)
        target = a @ a
        cost = (noise + target / 4) * rate**2 / 2
        return dict(
            n=int(np.count_nonzero(g)),
            observed=float(observed),
            target=float(target),
            noise=float(noise),
            against_fair=float(rate * observed - cost),
            against_stock=float(rate * (target - observed) - cost),
        )

    return dict(
        before=test(pre, False, slice(None)),
        after=test(rows, True, slice(None)),
        unchanged=test(rows, True, rows["prior"] == rows["g"]),
        back=test(rows, True, rows["end"] == rows["start"]),
    )


def check(info, mesh, rows):
    """Read the alternate word counts locally from the four partner contacts."""
    events = read.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    chosen = {}
    for t, e, x, g, q in zip(
        *(rows[k] for k in ("t", "e", "bit", "g", "q")), strict=True
    ):
        # Directly count how many signs would leave each outside pair stationary.
        count = [1, 1]
        used = chosen.setdefault(t, set())
        for j, home in enumerate(mesh.pair[e]):
            assert home not in used and not used.intersection(info["neighbors"][home])
            k = info["partners"][home].index(mesh.pair[e, 1 - j])
            for offset in (1, 2):
                wait, slot = divmod(k + offset, 3)
                digit = events[home, t + wait, slot]
                other = digit // 9 % 3
                assert digit // 27 == digit // 3 % 3 == 1 + q * (x == (j == 0))
                assert other == digit % 3
                for b in (0, 1):
                    a = 1 + int(q) * (b == 1 - j)
                    count[b] *= sum(
                        (a + other) // 2 + coin * ((a + other) % 2) == a
                        for coin in (0, 1)
                    )
        used.update(mesh.pair[e])
        if min(count) < 1 or count[1] / count[0] != 4.0 ** int(g):
            raise ValueError("mismatch in transaction multiplicity")
    return len(rows["e"])


def one(job):
    pin, info, tape = read.extract(job)
    mesh, _, pre, rows = read.collect(info, tape)
    n = check(info, mesh, rows)
    data = compare(info, tape, pre, rows)
    return job[1], pin, n, data


def run(data, extra, large):
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, n, y in pool.map(one, read.jobs(data, extra, large)):
            if key in cases:
                raise ValueError("duplicate")
            cases[key] = dict(checked=n, **y)
            if pin is not None:
                pins[key] = pin, None
            print(key, n, flush=True)
    read.replication.combine(pins, lambda z: len(z))
    ref = json.loads((read.HERE / "read.json").read_bytes())["cases"]
    if cases.keys() != ref.keys():
        raise ValueError("incomplete comparison")
    for k, row in cases.items():
        if row["checked"] != ref[k]["motion"]["after"]["n"]:
            raise ValueError("different selection")
    panels = {
        k: read.total([v for key, v in cases.items() if key.startswith(k)])
        for k in ("L2", "L3")
    }
    return dict(threshold=np.log(200 * 8 / 0.01), panels=panels, cases=cases)


if __name__ == "__main__":
    result = run(**vars(read.parser().parse_args()))
    (read.HERE / "meter.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
