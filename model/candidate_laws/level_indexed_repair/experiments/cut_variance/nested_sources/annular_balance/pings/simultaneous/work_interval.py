"""Recover payable work across the identified 57–34 exchange from existing paid books."""

from argparse import ArgumentParser
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REQUEST = (57, 1, 640)
RETURN = (34, 1, 641)
OTHER = (36, 2, 640)


def journal(events, grants):
    # The settled opening has one resident at every working home. Only its
    # surplus can pay. A fresh issue spends one, a receipt supplies one.
    balances = {}
    for home in set(events) | set(grants):
        work = int(home in grants)
        local = []
        for ticket, sent, credit, page, tag in events[home]:
            after = work + (-1 if sent else 1)
            assert after >= 0 and tag == 31
            local.append((ticket, sent, credit, page, work, after))
            work = after
        assert work == 0
        balances[home] = local
    return balances


def check(folder):
    old = run_path(str(folder / "read.py"))
    pings = folder.parent
    source = old["load"](pings.parents[2] / "books-202-1500.json.gz")
    sites = {int(h): site for h, site in source["sites"].items()}
    singles = old["load"](pings / "books.json.gz")
    joint = old["load"](folder / "simultaneous.json.gz")
    origins = run_path(str(pings / "read.py"))["origins"]
    for mask in ("2", "3"):
        start = origins(sites, source["modes"]["location"]["runs"][mask]["words"])
        frames = [
            ((), joint[f"{mask}/blank"]),
            ((57,), singles["arms"][mask]["57"]),
            ((36,), joint[f"{mask}/36"]),
            ((36, 57), joint[f"{mask}/36,57"]),
        ]
        for grants, books in frames:
            paid, received, _, events = old["decode"](
                books, sites, start, source["sink"]
            )
            local = journal(events, grants)
            if not grants:
                assert not paid and not received
                continue
            caller, peer = local[57], local[34]
            request = next(i for i, x in enumerate(caller) if x[0] == REQUEST)
            reply = next(i for i, x in enumerate(caller) if x[0] == RETURN)
            assert received[REQUEST][0] == 34 and received[RETURN][0] == 57
            assert peer[:2] == [
                (REQUEST, False, 1919, 3840, 0, 1),
                (RETURN, True, 1919, 3841, 1, 0),
            ]
            assert 34 not in grants and caller[request][4:] == (1, 0)
            window = caller[request : reply + 1]
            assert all(not x[1] for x in window[1:])
            extra = [x[0] for x in window[1:-1]]
            net_returned = window[-1][5] - window[0][5] - len(extra)
            assert net_returned == 1
            if grants == (57,):
                assert request == 0 and not extra
                assert caller[request][2:4] == (1914, 3832)
                assert caller[reply][2:] == (1915, 3833, 0, 1)
                assert local[36][0][0] == (57, 0, 640) and not local[36][0][1]
                assert local[36][1][:3] == (OTHER, True, 1915)
            elif grants == (36,):
                assert caller[0] == (OTHER, False, 1915, 3832, 0, 1)
                assert request == 1 and not extra
                assert caller[request][2:4] == (1915, 3833)
                assert caller[reply][2:] == (1916, 3834, 0, 1)
            else:
                assert request == 0 and extra == [OTHER]
                assert caller[request][2:4] == (1914, 3832)
                assert caller[1] == (OTHER, False, 1915, 3833, 0, 1)
                assert caller[reply][2:] == (1916, 3834, 1, 2)
                next_two = caller[reply + 1 : reply + 3]
                assert next_two == [
                    ((57, 2, 640), True, 1916, 3835, 2, 1),
                    ((57, 0, 640), True, 1916, 3836, 1, 0),
                ]
                assert [paid[x[0]][0] for x in next_two] == [82, 36]
                # Give the two pooled units bookkeeping labels solely to count
                # alternatives. Either available unit can pay the first issue.
                outcomes = set()
                for a, b in permutations(("returned by 34", "received from 36")):
                    pool = {"returned by 34", "received from 36"}
                    for name, note in zip((a, b), next_two, strict=True):
                        assert len(pool) == note[4]
                        pool.remove(name)
                        assert len(pool) == note[5]
                    outcomes.add((a, b))
                assert len(outcomes) == 2
            print(
                f"mask {mask}, grants {grants}: 57 records "
                f"{window[-1][2] - window[0][2]} receipt ticks, "
                f"{len(extra)} intervening off-link deposit(s), "
                f"{net_returned} unit returned by 34."
            )


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--simultaneous", type=Path, default=HERE)
    options = args.parse_args()
    if not __debug__:
        args.error("Run with assertions.")
    check(options.simultaneous.resolve())
