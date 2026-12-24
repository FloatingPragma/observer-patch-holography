"""Two local instruments applied to the same appointments after settlement."""

import json
from hashlib import sha256
from itertools import combinations
from random import Random
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_ratio.books import Links
from . import kernel, reader, prepare


def grid(x, error):
    """Common denominator of the proved steady sector. No position argument."""
    unit = 5**15
    if 2 * error * unit >= 1:
        raise ValueError("No unique grid point at this precision")
    values = np.array(
        [Q(int((z * unit + Q(1, 2)).floor()), unit) for z in x.flat], dtype=object
    ).reshape(x.shape)
    if np.any(abs(values - x) > error):
        raise ValueError("Outside the steady sector")
    return values


def quantize(x):
    return np.array(
        [Q(int((a * 65536 + Q(1, 2)).floor()), 65536) for a in x.flat], dtype=object
    ).reshape(x.shape)


def run_meter(rows, read, d, seed):
    """Use only the chosen projection. Its own first two reports fix its scale."""
    n = len(rows)
    step, values = reader.calibrate(read, d, rows[:2], n)
    rng = Random(seed)
    order = list(range(2, n))
    rng.shuffle(order)
    found = {}
    vis = []
    loss = []
    for i, x in enumerate(rows):
        # Check visibility before any normalization and before mixing.
        a, b = read(rows[0], x)
        norm = a * a + d * b * b
        vis.append(norm)
        if norm != (49 if d == 24 else 1):
            raise ValueError("Changed amplitude")
        if reader.lookup(read, d, rows[0], values, x) != [i + 1]:
            raise ValueError("Exact phase forecast missed")
        # Compare actual fringes on the mixed book before taking any mean.
        z = reader.fourth((a, b), d)
        if i:
            loss.append(
                1
                - reader.mul(
                    ((last[0] + z[0]) / 2, (last[1] + z[1]) / 2), (z[0], -z[1]), d
                )[0]
            )
        last = z
    for i in order:
        x = rows[i]
        gain = Q(rng.randrange(100, 201), 100)
        measured = quantize(x * gain)
        hits = reader.lookup(read, d, rows[0], values, measured, Q(1, 131072))
        if hits != [i + 1]:
            raise ValueError("Unresolved finite reading")
        found[i] = hits[0]
    # One half of the preceding return mixed into the fringe ensemble.
    defect = (1 - step[0]) / 2
    if defect <= 0 or set(loss) != {defect}:
        raise ValueError("No sensitivity to a misplaced event")
    return found, dict(
        step=list(map(str, step)),
        minimum=str(min(reader.gap(x, y, d) for x, y in combinations(values, 2))),
        square=str(vis[0]),
        mix_loss=str(defect),
    )


def measure(words, home, seed):
    sums = [reader.total(x) for x in words]
    differences = [reader.contrast(x) for x in words]
    a, low = run_meter(sums, reader.low, 24, seed)
    b, high = run_meter(differences, reader.high, 21, seed + 1)
    for i in range(2, len(words)):
        if a[i] != b[i] or a[i] != i + 1:
            raise ValueError("Mismatch on a shared event")
        # Replace just one channel, using only two received reports.
        common = (sums[i - 1] - sums[i]) / 3
        shift = words[i] + common[None, :]
        other = words[i - 1] - common[None, :]
        for x, slow, fast in ((shift, i, i + 1), (other, i + 1, i)):
            for read, f, d, k in (
                (reader.low, reader.total, 24, slow),
                (reader.high, reader.contrast, 21, fast),
            ):
                z = reader.fourth(read(f(words[0]), f(x)), d)
                if z != reader.fourth(read(f(words[0]), f(words[k - 1])), d):
                    raise ValueError(
                        "A projected replacement affected both instruments"
                    )
    return dict(home=int(home), held=len(a), low=low, high=high)


def agreement(s, data):
    # First absolute words are transported launch triples. Repeated corner bits
    # must agree within a home and across all copies surrounding the corner.
    links = Links(s, data[0])
    q = links.launch
    if not np.all((q == 2) | (q == 3)) or not np.array_equal(links.first, data[0]):
        raise ValueError("Inconsistent launch")
    votes = np.zeros(s.n_corners, dtype=int)
    votes[s.homes] = q.astype(int)
    if np.any(votes[s.homes] != q) or int((votes == 3).sum()) % 2:
        raise ValueError("Initial corner agreement failed")
    return int((votes == 3).sum())


def exact_check(s, op, data, error):
    reference = kernel.independent(s, op, 0, None)
    digest = sha256()
    for x in data:
        full = next(reference)
        if np.any(abs(full[:, :, :3] - x) > error):
            raise ValueError("Exact release outside enclosure")
        for home in full:
            for row in home:
                digest.update(
                    (
                        ",".join(
                            f"{int(a.numerator):x}/{int(a.denominator):x}" for a in row
                        )
                        + "\n"
                    ).encode()
                )
    return digest.hexdigest()


def experiment(level):
    seed = 14130337 + level
    centre, length = ((15, 5), (63, 10), (192, 16))[level - 2]
    s = Screen(level)
    pilot, sha, _ = kernel.release(s, law.opening(s, seed), 1)
    trials = []
    for colour in (range(3) if level == 2 else (0,)):
        blank, op = prepare.prepare_disk(s, pilot[0], centre, length, level - 2, colour)
        if colour == 0:
            control, control_sha, control_error = kernel.release(s, blank, length)
            if agreement(s, control) or any(
                np.any(reader.contrast(x)) for x in control[:, centre]
            ):
                raise ValueError("Blank carries a contrast")
            quiet = grid(control[:, centre], control_error)
        data, trace, error = kernel.release(s, op, length)
        marks = agreement(s, data)
        exact = exact_check(s, op, data, error) if level == 2 else None
        reports = []
        for i in [centre, *s.across[centre]]:
            words = grid(data[: length - int(i != centre), i], error)
            reports.append(measure(words, i, seed + 100 * int(i) + 10000 * colour))
            if i == centre and not np.array_equal(
                6 * words.sum(axis=1), 7 * quiet.sum(axis=1)
            ):
                raise ValueError("Control sum changed phase")
        trials.append(
            dict(
                colour=colour,
                marked=marks,
                sha256=trace,
                exact=exact,
                error=str(error),
                reports=reports,
            )
        )
    return dict(
        level=level,
        seed=seed,
        turn=level - 2,
        pilot=sha,
        control=control_sha,
        trials=trials,
    )


def survey():
    return [experiment(level) for level in (2, 3, 4)]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
