"""Reconstruct a finite causal set and a curved 3+1 order witness from one Janus book."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from .geometry import dependencies, embedding
from .readings import decode, distance


def counts(past, mask):
    """Counts in an induced suborder, including the selected vertices themselves."""
    n = mask.bit_count()
    pairs = sum((p & mask).bit_count() for a, p in enumerate(past) if mask & (1 << a))
    return dict(events=n, ordered=pairs, incomparable=n * (n - 1) // 2 - pairs)


def reconstruct(seals, receiver, version):
    """Use just one receiver's final seals in screen order and its hand reading."""
    if not __debug__:
        raise RuntimeError("Enable assertions for the all-pairs check")
    n = len(seals)
    if n not in (20, 80) or not 0 <= receiver < n:
        raise ValueError("Expected a receiver on the 20- or 80-home Janus screen")
    for own, inbox in seals:
        if len(own) != 3 or len(inbox) != 3 or any(not 1 <= len(p) <= 3 for p in inbox):
            raise ValueError("Incomplete seal or invalid prefix length")
        for x, q, y, w in own:
            if x not in (-1, 1) or y not in (-1, 1) or w != x * y or q not in range(12):
                raise ValueError("Invalid signed page")
    try:
        g = decode(seals)
        d = distance(g)
    except (ValueError, AssertionError) as exc:
        raise ValueError("Missing, inconsistent or ambiguous reciprocal receipts") from exc
    T = 4 + max(d[receiver].values())
    if version != T:
        raise ValueError("Hand reading disagrees with the decoded final collection")
    arrivals = [
        [[i for i in range(n) if row[i] == r] for r in range(T - 3)] for row in d
    ]
    # Event identifier h*T + v - 1. Take the strict transitive closure using
    # the version as a topological rank, without the cone distance formula.
    arcs = [list(e) for e in dependencies(g, T)]
    past = [0] * (n * T)
    for a, b in sorted(arcs, key=lambda ab: ab[1] % T):
        assert a % T < b % T
        past[b] |= past[a] | (1 << a)
    all_events = (1 << (n * T)) - 1
    common = all_events
    for h in range(n):
        end = h * T + T - 1
        common &= past[end] | (1 << end)
    assert common == sum(15 << (h * T) for h in range(n))
    end = receiver * T + T - 1
    through_receiver = past[end] | (1 << end)
    scopes = dict(
        common=counts(past, common),
        receiver=counts(past, through_receiver),
        reconstructed=counts(past, all_events),
    )
    check = embedding(dict(seals=seals, arrivals=arrivals), past=past)
    assert scopes["reconstructed"]["ordered"] == check["ordered"]
    assert scopes["reconstructed"]["incomparable"] == check["unrelated"]
    # A bad choice of cylinder lengths joins two independent replies.
    # R(i,1) -> seal(j) <- R(j,3), where j asks i the first question.
    i, j = receiver, g[receiver][0]
    a, b, c = i * T, j * T + 2, j * T + 3
    assert [a, c] in arcs and [b, c] in arcs and not (past[b] & (1 << a))
    height = T + 2
    gap = b % T - a % T
    span = (c % T - a % T) + (c % T - b % T)
    # Original lengths forbid this link. At scale 1/3 even the path
    # including all three possible chamber crossings fits in the gap.
    assert span * (height - 1) > gap * height
    assert span * (2 * T * height) + 9 < gap * (6 * T * height)
    # One home step after scaling has distance at most height - 1/2.
    # A constant speed path of length sqrt(height**2 - 1) fits.
    assert (2 * height - 1) ** 2 < 4 * (height**2 - 1)
    witness = dict(
        spatial_dimension=3,
        time_coordinate="v",
        tube_length_per_version=[T + 1, T + 2],
        chamber_diameter_bound=[1, 2 * T * (T + 2)],
        graph_gap=[check["margin_numerator"], T + 2],
        smooth_gap_lower_bound=[1, 2 * (T + 2)],
        clock_scale_in_hand_steps=T + 2,
        short_tube_control=dict(path=[a, c, b], scale=[1, 3], time_gap=gap),
    )
    order_hash = sha256(json.dumps(arcs, separators=(",", ":")).encode()).hexdigest()
    return dict(
        scopes=scopes, witness=witness, dependencies=arcs, order_sha256=order_hash,
        arrivals=arrivals,
    )


def verify_collections(derived, seals, books, clocks):
    """Only after reconstruction, compare against all actual local records."""
    expected = derived["arrivals"]
    for h, (row, log, versions) in enumerate(zip(expected, books, clocks, strict=True)):
        if versions != list(range(1, len(row) + 4)):
            raise ValueError(f"Clock mismatch at home {h}")
        seen = {}
        for r, (batch, book) in enumerate(zip(row, log, strict=True)):
            seen.update((i, seals[i]) for i in batch)
            if seen != book:
                raise ValueError(f"Collection mismatch at home {h}, version {4 + r}")


def replay(n, seed, receiver, order=0):
    from .. import law, network

    if n not in (20, 80) or not 0 <= receiver < n or order not in (0, 1, 2):
        raise ValueError("Invalid Janus screen, home or schedule")
    pages, books, _, clocks = law.run(int(n == 80), law.opening(n, seed), order=order)
    last = books[receiver][-1]
    seals = [last[h] for h in range(n)]
    version = clocks[receiver][-1]
    result = reconstruct(seals, receiver, version)
    verify_collections(result, seals, books, clocks)
    return dict(
        law="Janus v1", homes=n, seed=seed, schedule=order, receiver=receiver,
        last_version=version, seals=seals, digest=network.digest(pages, books),
        **result,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--homes", type=int, choices=(20, 80), default=20)
    parser.add_argument("--seed", type=int, default=1044)
    parser.add_argument("--observer", type=int, help="screen home, defaults to the last home")
    parser.add_argument("--order", type=int, choices=(0, 1, 2), default=0)
    parser.add_argument("--export", type=Path, help="write a new JSON file with book and edges")
    args = parser.parse_args(argv)
    receiver = args.observer if args.observer is not None else args.homes - 1
    if not 0 <= receiver < args.homes:
        parser.error("observer outside the screen")
    data = replay(args.homes, args.seed, receiver, args.order)
    if args.export:
        with args.export.open("x", encoding="utf-8") as output:
            json.dump(data, output, separators=(",", ":"))
            output.write("\n")
    summary = {k: v for k, v in data.items() if k not in ("seals", "dependencies", "arrivals")}
    summary["arcs"] = len(data["dependencies"])
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
