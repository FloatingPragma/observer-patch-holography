"""Run Janus and read one observer's journal after delivery."""

import argparse
import json

from .law import opening, run


def report(observer, history, clock):
    """Read only this receiver's seals. Each author's own pages count once."""
    final = history[-1]
    own, _ = final[observer]
    mismatches = []
    exchanges = 0
    for home in sorted(final):
        replies, _ = final[home]
        exchanges += len(replies)
        for version, page in enumerate(replies, 1):
            if page.x != page.y:
                mismatches.append({"home": home, "version": version, **page._asdict()})

    return {
        "law": "Janus",
        "status": "Research candidate. The final law has not been found.",
        "observer": observer,
        "homes": len(final),
        "last_version": clock[-1],
        "replies": [
            {"version": version, **page._asdict()}
            for version, page in zip(clock[:3], own, strict=True)
        ],
        "growth": [
            {"version": version, "seals": len(book)}
            for version, book in zip(clock[3:], history, strict=True)
        ],
        "exchanges": exchanges,
        "agreements": exchanges - len(mismatches),
        "disagreements": len(mismatches),
        "mismatch_examples": mismatches[:3],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--homes", type=int, choices=(20, 80), default=20)
    parser.add_argument("--seed", type=int, default=321)
    parser.add_argument(
        "--observer", type=int, default=0, help="Zero-based home index."
    )
    parser.add_argument(
        "--order",
        type=int,
        choices=(0, 1, 2),
        default=0,
        help="Choose ready homes in ascending (0), descending (1) or mixed (2) order.",
    )
    args = parser.parse_args(argv)
    if not 0 <= args.observer < args.homes:
        parser.error(f"--observer must be between 0 and {args.homes - 1}")
    level = 0 if args.homes == 20 else 1
    _, books, _, clocks = run(level, opening(args.homes, args.seed), args.order)
    print(
        json.dumps(
            report(args.observer, books[args.observer], clocks[args.observer]), indent=2
        )
    )


if __name__ == "__main__":
    main()
