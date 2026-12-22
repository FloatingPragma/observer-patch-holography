"""Check each sealed copy and recover all interval boundaries from the contact words."""

from pathlib import Path
import json
import numpy as np

from ...chime import sphere
from ...unison_loom import connection
from .. import law, run
from . import settle as s

ROOT = s.HERE / "records"


def manifest(root=ROOT, *, book=s.BOOK, pin=s.pin):
    meta = json.loads((root / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(book) or any(meta[n] != v for n, v in pin().items()):
        raise ValueError("changed experiment")
    return meta["cases"]


def delivery(key, root=ROOT, *, reveal=False, settings=s.BOOK, pin=s.pin):
    case = manifest(root, book=settings, pin=pin)[key]
    src = root / key
    if {f: s.digest(src / f) for f in run.booking.FILES} != case["files"]:
        raise ValueError("changed settlement")
    log = json.loads((src / "home.json").read_bytes())
    level, seed, _ = settings[key]
    if (log["level"], log["seed"], log["passes"], log["strict_repairs"]) != (
        level,
        seed,
        case["writes"],
        case["strict"],
    ):
        raise ValueError("wrong sphere")
    with np.load(src / "pass.npz") as tape, np.load(src / "versions.npz") as book:
        sample = log, dict(tape), dict(book)
    seals = run.check_copies(*sample)
    info, tape, hands, seal = law.deliver(*sample, 0)
    for h in (3, 2):
        head, other, signs, se = law.deliver(*sample, h)
        if (
            head != info
            or se["receiver"] != h
            or se["active_sha256"] != seal["active_sha256"]
        ):
            raise ValueError("mismatched delivery")
        for k in tape:
            np.testing.assert_array_equal(tape[k], other[k], strict=True)
        np.testing.assert_array_equal(signs, hands, strict=True)
        seals.append(se)
    if seals != case["seals"] or "seed" in info:
        raise ValueError("wrong receiver")
    if reveal:
        return info, tape, hands
    return info, tape


def observe(key, info, tape, *, settings=s.BOOK):
    level, _, arm = settings[key]
    pairs, _, cuts, vacancy, paths = s.layout(level)
    np.testing.assert_array_equal(pairs, connection.Mesh(info).ends)
    n = len(info["initial_loads"])
    words = sphere._codes(info).reshape(n, -1, 3).transpose(1, 0, 2).astype(int)
    close = words[:, :, -1] // 3 % 3
    np.testing.assert_array_equal(words[0, :, 0] // 27, info["initial_loads"])
    np.testing.assert_array_equal(words[1:, :, 0] // 27, close[:-1])
    np.testing.assert_array_equal(words[:, :, 1:] // 27, words[:, :, :-1] // 3 % 3)
    a, b = pairs.T
    t = info["passes"]

    def read(i, j):
        loc = tape["lab"][:, i] == j[None, :, None]
        if not np.all(loc.sum(2) == 1):
            raise ValueError("missing slot")
        return words[np.arange(t)[:, None], i, loc.argmax(2)]

    x, y = read(a, b), read(b, a)
    np.testing.assert_array_equal(x // 27, y // 9 % 3)
    np.testing.assert_array_equal(x % 3, y // 3 % 3)
    gain = x // 3 % 3 - x // 27
    np.testing.assert_array_equal(gain, y // 27 - y // 3 % 3)
    expected = np.zeros_like(gain[: s.END])
    if arm != "blank":
        expected[0] = cuts[0] + (1 if arm == "pp" else -1) * cuts[1]
    address = {tuple(row): i for i, row in enumerate(pairs)}
    answers = []
    for i, (home, m, v) in enumerate(paths):
        # Infer the complete sequence from the gain history, including its direction.
        def trips(j, k):
            e = address[min(j, k), max(j, k)]
            h = gain[: s.END, e] * (1 if k < j else -1)
            use = np.flatnonzero(h)
            np.testing.assert_array_equal(h[use], [1, -1] * 8)
            return use.reshape(-1, 2) + 1

        for (d, u), (r, z), scheduled in zip(
            trips(home, m), trips(m, v), s.rounds(i), strict=True
        ):
            if (d, r, z, u) != scheduled:
                raise ValueError("different timing")
            for at, j, k in ((d, home, m), (r, m, v), (z, v, m), (u, m, home)):
                e = address[min(j, k), max(j, k)]
                expected[at - 1, e] = 1 if k < j else -1
                if (x[at - 1, e] // 27 + x[at - 1, e] // 9 % 3) != 3:
                    raise ValueError("not a double transfer")
            for role, j, k, start, stop in ((0, home, m, d, u), (1, m, v, r, z)):
                if not law.trigger(words[start - 1, j]) or not law.trigger(
                    words[stop - 1, k]
                ):
                    raise ValueError("missing reset or answer")
                if np.any(close[start - 1 : stop - 1, j] != 1) or np.any(
                    law.trigger(words[start : stop - 1, j])
                ):
                    raise ValueError("interrupted")
                answers.append([role, i, j, k, start, stop, r - d, z - r])
    np.testing.assert_array_equal(gain[: s.END], expected)
    if np.any(close[: s.END, vacancy]) or not np.all(
        close[: s.END].sum(axis=1) == n + len(paths) - 1
    ):
        raise ValueError("lost vacancy")
    rows = np.array(answers)
    if len(set(map(tuple, rows[:, [3, 5]]))) != len(rows):
        raise ValueError("reused sign")
    return rows, gain, words


if __name__ == "__main__":
    import sys

    base = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT
    for name in s.BOOK:
        measurements = delivery(name, base)
        rows, _, _ = observe(name, *measurements)
        print(name, len(rows), flush=True)
