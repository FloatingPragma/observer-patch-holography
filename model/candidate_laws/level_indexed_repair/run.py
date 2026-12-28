"""Simulate Level Indexed Repair and read Ada's and Bea's records."""

import argparse
import json
from pathlib import Path

if __package__:
    from .engine import Settlement, prepare
else:
    from engine import Settlement, prepare


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--level",
        type=int,
        choices=(0, 1, 2, 3, 4, 5, 202),
        help="Whole levels 0–5 or bounded patch 202 (default 1)",
    )
    p.add_argument(
        "--placement", type=int, help="Seed for five source locations (default 1)"
    )
    p.add_argument("--seed", type=int, help="Seed for the initial hands (default 1477)")
    p.add_argument("--stock", type=int, help="Grant per working register (default 4)")
    p.add_argument(
        "--mute-fifth", action="store_true", help="Withhold only the fifth source label"
    )
    p.add_argument(
        "--reverse-priority",
        action="store_true",
        help="Change the receiver priority in the law",
    )
    p.add_argument(
        "--reverse-work",
        action="store_true",
        help="Reverse independent computation, leaving priorities intact",
    )
    p.add_argument("--resume", type=Path, help="Restore a saved ordinary opening")
    p.add_argument(
        "--save", type=Path, help="Save a new checkpoint with local journals"
    )
    p.add_argument(
        "--pause-after",
        type=int,
        help="Pause after this many computational half-services",
    )
    p.add_argument("--journal", help="Print Ada, Bea or TRIANGLE/LANE as JSON lines")
    p.add_argument(
        "--json", action="store_true", help="Print the complete comparison as JSON"
    )
    p.add_argument(
        "--detector",
        choices=("early", "deferred", "reuse", "dark"),
        help="Fully settle a mounted Level 5 trial",
    )
    p.add_argument(
        "--appointment",
        type=int,
        help="Appointment in the detector's 81-cycle (default 40, dark 0)",
    )
    p.add_argument(
        "--donor",
        action="store_true",
        help="Add a funded turn between the two early shots",
    )
    args = p.parse_args()
    if args.journal and args.json:
        p.error("Choose either --journal or --json")
    if args.pause_after is not None and (args.pause_after < 0 or not args.save):
        p.error("--pause-after needs a nonnegative count and --save PATH")
    custom = (
        any(v is not None for v in (args.level, args.placement, args.stock, args.seed))
        or args.mute_fifth
        or args.reverse_priority
    )
    if (args.resume or args.detector) and custom:
        p.error("A checkpoint or mounted trial fixes its own opening")
    if args.detector and (args.resume or args.save):
        p.error("Checkpointing is available for ordinary openings only")
    if (args.appointment is not None or args.donor) and not args.detector:
        p.error("Select --detector for a mounted appointment or donor")
    shot = None
    try:
        if args.detector:
            if __package__:
                from .detector import settle
            else:
                from detector import settle

            i = args.appointment
            if i is None:
                i = 0 if args.detector == "dark" else 40
            shot, b = settle(args.detector, i, args.donor, args.reverse_work)
            settings = dict(
                level=5,
                placement=3,
                detector=args.detector,
                appointment=i,
                donor=args.donor,
            )
        else:
            if args.resume:
                b, settings = Settlement.load(args.resume)
            else:
                settings = dict(
                    level=1,
                    placement=1,
                    seed=1477,
                    stock=4,
                    mute_fifth=args.mute_fifth,
                    reverse_priority=args.reverse_priority,
                )
                for name in ("level", "placement", "seed", "stock"):
                    if getattr(args, name) is not None:
                        settings[name] = getattr(args, name)
                b = Settlement(prepare(**settings))
            b.advance(
                -1 if args.pause_after is None else args.pause_after, args.reverse_work
            )
            if args.save:
                b.save(args.save, settings)
        if args.journal:
            who = args.journal.lower()
            if who in ("ada", "bea"):
                h = 0 if who == "ada" else b.a.bea
            else:
                name, lane = map(int, who.split("/"))
                if lane not in (0, 1):
                    raise ValueError("Lane must be 0 or 1")
                h = 2 * b.a.names.index(name) + lane
            for event in b.journal(h):
                print(json.dumps(event))
            return
    except (ValueError, KeyError, OSError) as err:
        p.error(str(err))
    r = b.report()
    r["preparation"] = settings
    if shot:
        r["mounted"] = shot
    if args.json:
        print(json.dumps(r, indent=2))
        return
    print(
        f"Level Indexed Repair 0.1 | Level {b.a.level} {r['domain']} | {r['triangles']:,} triangles"
    )
    print(
        f"{'Settled' if b.settled else 'Paused'} after {r['payments']:,} payments. Collected {r['absorbed']:,} units."
    )
    for name, book in zip(("Ada", "Bea"), r["readers"], strict=True):
        clock = book["clock"]
        print(
            f"{name} at {'/'.join(map(str, book['address']))} received {clock['credit']:,} credits "
            f"({clock['laps']} turns, sector {clock['sector']}). Confirmed through credit {book['confirmedCredits']}."
        )
    same_page = b.page[0] == b.page[b.a.bea]
    shared = int(((b.ack != 0) & same_page).sum())
    print(
        f"{len(r['witnesses'])} source-pair offers acknowledged. "
        f"Both readers retain the same original for {shared}."
    )
    for w in r["witnesses"]:
        print(
            f"  {w['sources']}  {'/'.join(map(str, w['writer']))} at credit {w['writerCredit']}  →  Ada at {w['AdaAcknowledgementCredit']}"
        )
    if shot:
        for i, s in enumerate(shot["shots"], 1):
            receipt = s["receipt"]
            print(
                f"Shot {i}  "
                + (
                    f"door {receipt[1]}, register {receipt[2]}, local credit {receipt[4]}"
                    if receipt
                    else "no click"
                )
            )
        print(
            f"Bea received the final page at {shot['mail']['BeaCredit']}. Ada confirmed at {shot['mail']['AdaReturnCredit']}."
        )
    print("History", r["historyDigest"])


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        pass
