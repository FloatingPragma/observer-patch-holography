"""Cross-level transfer of disturbed histories, with one observed rotation."""

from collections import deque
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge.packet_clock.field import unfold
from ..hinge_ratio.agreement import switched
from . import kernel, prepare, rays, relay


def frame(words, shift):
    return np.roll(words, (shift, shift), axis=(-2, -1))


def corresponding(a, b, i, j, rotation, depth):
    """Continue a cyclic correspondence through identified contacts only."""
    found = {i: (j, rotation, 0)}
    queue = deque([i])
    while queue:
        v = queue.popleft()
        w, k, d = found[v]
        if d == depth:
            continue
        for p in range(3):
            q = (p + k) % 3
            left = int(a.across[v, p])
            right = int(b.across[w, q])
            shift = (int(b.back[w, q]) - int(a.back[v, p])) % 3
            if left not in found:
                found[left] = (right, shift, d + 1)
                queue.append(left)
            elif found[left][:2] != (right, shift):
                raise ValueError("Inconsistent correspondence")
    if len({v for v, _, _ in found.values()}) != len(found):
        raise ValueError("Folded correspondence")
    return found


def prepare_books(level, home, radius, turn, colour, seed):
    s = Screen(level)
    chart = unfold(s, home, radius, origin=(0, 0, 0, turn))
    [source] = [int(i) for i, row in chart.items() if row[:3] == (2, 1, 0)]
    pilot, sha, _ = kernel.release(s, law.opening(s, seed), 1, bits=112)
    _, op = prepare.prepare_disk(s, pilot[0], home, radius, turn, colour)
    books = []
    traces = []
    for opening in (op, switched(s, op, [source])):
        data, trace, bound = kernel.release(s, opening, 11, bits=112)
        books.append(data)
        traces.append(trace)
    return (
        s,
        books,
        dict(
            level=level,
            seed=seed,
            home=home,
            source=source,
            pilot=sha,
            quiet=traces[0],
            pulse=traces[1],
            error=str(bound),
        ),
        bound,
    )


def forecast(a, b, i, j, inputs, first):
    [rotation] = [k for k in range(3) if np.array_equal(frame(inputs[0, i], k), first)]
    mapping = corresponding(a, b, i, j, rotation, 9)
    return rotation, [
        (right, 10 - d, frame(inputs[: 11 - d, left], shift))
        for left, (right, shift, d) in mapping.items()
    ]


def compare(predictions, observations, error):
    held = outside = missed = 0
    for home, n, values in predictions:
        other = observations[: n + 1, home]
        if np.any(values[:n] != other[:n]):
            raise ValueError("Disagreement inside the cone")
        # Require well-resolved detector bins on each compared report.
        seen = rays.detector(other, error, relay.BITS)
        model = rays.detector(values, error, relay.BITS)
        held += 9 * n
        outside += 9
        off = abs(values[n] - other[n]) > 2 * error
        if np.any(off != (seen[n] != model[n])):
            raise ValueError("Detector and enclosure disagree outside the cone")
        missed += int(np.sum(off))
    return dict(held=held - 9, next_words=outside, next_disagreements=missed)


def experiment():
    a, old, left, e = prepare_books(3, 63, 10, 0, 1, 14130417)
    b, new, right, f = prepare_books(4, 192, 16, 1, 0, 14130418)
    results = []
    for inputs, target in zip(old, new, strict=True):
        turn, predictions = forecast(a, b, 63, 192, inputs, target[0, 192])
        # Every incoming word on the first group is an exact signed integer.
        results.append(dict(rotation=turn, **compare(predictions, target, max(e, f))))
    wrong = [
        int(np.sum(abs(frame(old[1][:10, 63], k) - new[1][:10, 192]) > e + f))
        for k in range(3)
    ]
    quiet = int(np.sum(abs(frame(old[0][:10, 63], turn) - new[1][:10, 192]) > e + f))
    pulse_words = 0
    pulse_homes = 0
    for home, n, _ in predictions:
        difference = abs(new[0][:n, home] - new[1][:n, home])
        changed = rays.detector(new[0][:n, home], f, relay.BITS) != rays.detector(
            new[1][:n, home], f, relay.BITS
        )
        if np.any((difference > 2 * f) != changed):
            raise ValueError("Unresolved pulse count")
        pulse_words += int(changed.sum())
        pulse_homes += int(changed.any())
    return dict(
        left=left,
        right=right,
        comparisons=results,
        rotation_errors=wrong,
        quiet_errors=quiet,
        pulse_words=pulse_words,
        pulse_homes=pulse_homes,
    )


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2))
