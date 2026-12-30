"""Check the spatial support of the paid gravity laboratory and each full range purchase."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOTION = run_path(str(HERE.parent / "read.py"))
SOURCE = run_path(str(MOTION["SOURCE"] / "acquire.py"))
RADAR = HERE.parents[1] / "clock_ruler/local_phases"
PORTS = run_path(
    str(HERE.parents[3] / "particle_identification/families/flags/geometry.py")
)


def verify(width):
    def load(path):
        return MOTION["load"](path)[str(width)]

    motion = load(HERE.parent / "books.json.gz")
    legs = load(HERE / "books.json.gz")
    forwards = load(RADAR / "bracket.json.gz")
    reverses = load(RADAR / "reversed/books.json.gz")
    trace = {}
    arms = iter(("C3", "blank", "direct"))

    def capture(opening, pairs, loc, register, words, clock, bids):
        from continuation import advance_reserved, reserve

        arm = next(arms)
        participants = set()

        def local(book):
            for addr, raw in book.items():
                u = int(addr)
                if not raw:
                    continue
                participants.add(u)
                chart = register(u)
                expected = [
                    2 * n + 1 - u % 2 if PORTS["working"](202, n) else None
                    for n in PORTS["neighbors"](202, u // 2)
                ]
                assert chart["doors"] == expected
                active = sorted(n for n in expected if n is not None)
                assert chart["incoming"] == active + [None] * (3 - len(active))
                for byte in bytes.fromhex(raw):
                    op = byte % 8
                    assert op < 6
                    if op < 3:
                        assert chart["doors"][op] is not None
                    else:
                        assert chart["incoming"][op - 3] is not None

        def prices(offers):
            for attempts in offers:
                for book in attempts:
                    local(book)

        for archive in (legs, forwards, reverses):
            trial = archive["trials"][arm]
            local(trial["formation"])
            prices(trial["opening_bids"])
        # Use final receipts, including those bracketing the target events.
        series = forwards["trials"][arm]["continuation"]["series"]
        shots = [series[k]["shots"]["bracket"] for k in ("T1", "X0", "X1")]
        rev = reverses["trials"][arm]["continuation"]["series"]["T1"]["shots"]
        shots.extend(item["end"] for item in rev.values())
        for experiment in legs["trials"][arm]["continuation"].values():
            shots.extend(experiment["shots"].values())
        for shot in shots:
            local(shot["words"])
            prices(shot["bids"])
        if arm == "blank":
            # The original 96-grant survey enrolled only a subset of the
            # journals. Regenerate the entire book to check the unsurveyed payees.
            columns = motion["survey"]["columns"]["96"]
            survey_homes = set()
            for h, reported in columns.items():
                funds = {loc(int(h)): 96}
                shot = reserve(opening, funds)
                advance_reserved(shot, funds)
                complete = words(opening, shot)
                assert shot.settled
                assert all(complete.get(k, "") == v for k, v in reported.items())
                assert int(shot.debit.sum() - opening.debit.sum()) == int(
                    shot.credit.sum() - opening.credit.sum()
                )
                local(complete)
                survey_homes.update(complete)
            assert len(columns) == 20 and len(survey_homes) == 234
        trace[arm] = sorted(participants)
        return {}

    SOURCE["mount"](width, continuation=capture, pending_at_20=False)
    return trace


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    narrow = verify(14)
    assert verify(18) == narrow
    print(
        "Matched full-sphere ports on participating homes:",
        {k: len(v) for k, v in narrow.items()},
    )
    print(
        "All 20 complete range purchases settle, with no outward loss on either collar."
    )
