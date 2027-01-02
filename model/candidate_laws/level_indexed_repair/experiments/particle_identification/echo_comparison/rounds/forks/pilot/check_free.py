"""Read the phase contrast, buyer veto and path controls on one uninterrupted release."""
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "read.py"))
L = P["LOOPS"]
ROUTE = [317, 376, 321, 376, 441, 376, 317, 372, 437, 504, 579, 504, 437,
         506, 581, 506, 439, 508, 439, 374, 439, 506, 437, 372, 315, 260]


def answer(case):
    """Use only the first entry of 215 and its native final reading."""
    word = case["books"].get("215", "")
    return word.startswith("03") and case["end"][0] == 10 and case["end"][2] == 59


def audit():
    raw = decompress((HERE / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "3892ac3c883cf2e4c615d54c70822db5c9587b919b7550b065c48b6307d05af9"
    data = json.loads(raw)
    past = L["load"](P["LAB"] / "past.json.gz")
    census = L["load"](P["LAB"] / "census.json.gz")
    first, extra = P["load"]("readings"), P["load"]("extra")
    roster = data["roster"]
    assert roster["215"][1] == [170, 260, 264]
    assert set(data["arms"]) == set(L["ARMS"])
    assert data["arms"]["original"] == data["arms"]["replaced"]
    for arm, runs in data["arms"].items():
        pilots = {**first["arms"][arm], **extra["arms"][arm]}
        opening = past["at25/"+arm]
        start = L["clocks"](opening)
        assert set(runs) == {"full", "hole"}
        for mode, cases in runs.items():
            full = mode == "full"
            assert set(cases) == {"setup", "317", "139", "143", "139+317", "143+317"}
            setup = cases["setup"]
            assert setup["books"] == {"315": "0001", "372": "03", "374": "03"}
            assert setup["end"] == [7, 148, 52]
            prep = set(ROUTE) - {317, 260, 315, 372, 374}
            if not full:
                prep.remove(579)
            assert not (set(map(int, opening)) & prep)
            assert setup["tickets"] == sorted([[h, 0, 1] for h in prep]+[[315, 1, 2]])
            history = P["history"](roster, setup["books"], start)
            prepared = start.copy()
            for u, row in history.items():
                prepared[u] = row[-1][1]
            for label, case in cases.items():
                if label == "setup":
                    continue
                buyers = sorted(map(int, label.split("+")))
                assert case["tickets"] == [[u, len(opening[str(u)][2])//2, 1] for u in buyers]
                at = P["history"](roster, case["books"], prepared)
                last = at[215][-1][1] if at[215] else prepared[215]
                assert case["end"] == [last[215], last[0], last[71]]
                if 317 in buyers:
                    path = ROUTE if full else ROUTE[:ROUTE.index(579)+1]
                    window = path[:-1] if full and len(buyers) == 2 else path
                    P["prefix"](roster, case["books"], window)
                    if full:
                        assert P["ops"](roster, case["books"], 315)[:2] == [-372, 260]
                assert answer(case) == (full and label == "139+317")

            assert cases["317"]["end"] == ([10, 156, 59] if full else [7, 148, 52])
            if full:
                # Outside the supplied menu, a single grant can mimic the pair.
                _, single, _ = P["bare"](census, arm, 96)
                pair = cases["139+317"]["books"]
                assert single["215"] == pair["215"]
                for books, clocks in ((single, start), (pair, prepared)):
                    marks = P["history"](roster, books, clocks)[215]
                    assert [(v, r[0], r[71]) for v, r in marks] == [
                        (170, 156, 57), (260, 156, 57), (264, 156, 59)
                    ]
                assert cases["317"]["books"]["215"] == "040203000501"
            else:
                assert sum(len(w)//2 for w in cases["317"]["books"].values()) == 20
            for u in (139, 143):
                alone = cases[str(u)]
                pair = cases[f"{u}+317"]
                path, books, _ = P["bare"](census, arm, u)
                assert alone["books"] == books and alone["end"] == [10, 156, 57]
                assert path.index(260) == 25 and set(path[:25]).isdisjoint(ROUTE)
                assert path[24] == 215
                assert pair["books"]["215"] == alone["books"]["215"] == "030204000501"
                if not full:
                    assert set(books).isdisjoint(cases["317"]["books"])
                    assert pair["books"] == {**books, **cases["317"]["books"]}
                    assert pair["end"] == alone["end"]
                    continue
                P["prefix"](roster, pair["books"], path[:26])
                assert P["ops"](roster, pair["books"], 260)[:4] == [-215, -315, 215, 213]
                # Beyond the split, check the reference and the probe against
                # their locally triggered copies. Later traffic can extend a book.
                for h, w in pilots[str(u)][1]["books"].items():
                    if h not in ("260", "315", "372"):
                        assert pair["books"][h].startswith(w)
                expected = "050003040102" if u == 139 else "050004010302"
                assert pair["books"]["135"].startswith(expected)
                assert pair["end"] == [10, 156, 59 if u == 139 else 57]
        print(arm, "both branches reached 260 together and the first payer veto worked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require assertions.")
    audit()
