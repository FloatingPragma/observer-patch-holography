"""Compare a captured grant, a direct deposit and independently clocked substitutes."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x.py"))
RELAY_DIR = HERE.parents[4] / "openwave/charge/coverage/central/optical_product"
RELAY = run_path(str(RELAY_DIR / "relay.py"))
LAB, EXP, DRIVE, D, B, X, L, R, N = (
    OPEN[k] for k in ("LAB", "EXP", "DRIVE", "D", "B", "X", "L", "R", "N")
)
T, Z, K, P = (RELAY[k] for k in ("T", "Z", "K", "P"))
F, LEAD = 32676874, 32676965
WATCH = (X, L, D, B, F, R, T, N, Z, K, P)
CASES = ("flight", "B", "D", "direct", "fork", "clocked", "divert", "blank")
CAP = LAB["load"](HERE / "opened_x.json.gz")["flights"]
ARCHIVE_RELAY = LAB["load"](RELAY_DIR / "relay.json.gz")
CHALLENGE = LAB["load"](HERE / "catch_release.json.gz")["rows"]


def one(width, sense, case):
    mesh, ids, _ = DRIVE["mount"](width, sense, "blank", "V-first")
    h, s = mesh.hand.copy(), mesh.stock.copy()
    h[ids[D]] = LAB["peers"](D).index(N if case == "divert" else X)
    if case == "clocked":
        # X starts one door earlier; a balancing payment to a vacant R
        # restores X's original ready door before the independent challenge.
        h[ids[X]] = LAB["peers"](X).index(R)
        assert s[ids[R]] == 1
        s[ids[R]] = 0
    cold = LAB["SP"]["Settlement"](replace(mesh, stock=s, hand=h)).advance()
    assert cold.settled and not LAB["book"](cold) and not cold.mask.any()
    origin = {
        "flight": [1940],
        "B": [B],
        "D": [D],
        "fork": [LEAD],
        "direct": [X],
        "clocked": [X, LEAD],
        "divert": [1940],
        "blank": [],
    }[case]
    bank = LAB["reserve"](cold, [ids[u] for u in origin])
    if case == "clocked":
        LAB["admit"](bank, [ids[X]])
        assert bank.settled and not LAB["book"](bank) and bank.stock[ids[X]] == 1
        LAB["admit"](bank, [ids[LEAD]])
    else:
        LAB["admit"](bank, [ids[u] for u in origin])
    assert bank.settled
    old = LAB["book"](bank)
    start = LEAD if case == "clocked" else (origin[0] if origin else None)
    path = DRIVE["READ"]["path_of"](old, start) if old else []
    encoded = EXP["RIG"]["serialize"](old, path)
    if case in ("flight", "B", "divert"):
        code = "last" if case == "B" else "flight"
        expected = OPEN["OPTICAL"]["trials"][f"{sense}/{code}"]["prefixes"]["at_D"]
        assert encoded[:-4] == expected
    if case in ("fork", "clocked"):
        assert path == [LEAD, F, B, T, B, D, X] + ([R] if case == "clocked" else [])
    if case == "D":
        assert path == [D, X]
    if case in ("direct", "blank"):
        assert not encoded

    def prices():
        return {u: EXP["assay"](bank, ids, u) for u in WATCH}

    def local():
        return {u: bank.words(ids[u]).tobytes().hex() for u in WATCH}

    baseline = prices()
    local_capture = local()
    paired = [RELAY["listen"](bank, ids, i, g) for i, g in RELAY["ARM"]]
    if case in ("flight", "B", "divert"):
        source = "last" if case == "B" else "flight"
        v = N if case == "divert" else X
        assert (
            paired
            == ARCHIVE_RELAY[f"original/{sense}/{source}/{D}/{v}/after"]["paired"]
        )
        prev = CAP[f"{sense}/{source}/{v}"]["clear"]
        for u in baseline:
            if str(u) in prev:
                assert baseline[u] == prev[str(u)]

    # The five paid relay questions above are each on a separate copy. The
    # common native release below has one new grant and unrestricted service.
    earlier_drain = int(bank.stock[bank.a.sink])
    bank = LAB["reserve"](bank, [ids[X]])
    LAB["admit"](bank, [ids[X]], limit=0)
    admitted = {u: EXP["assay"](bank, ids, u) for u in (X, L)}
    bank.advance()
    assert bank.settled
    new = LAB["book"](bank)
    assert all(new[u].startswith(w) for u, w in old.items())
    suffix = {
        u: w[len(old.get(u, "")) :] for u, w in new.items() if w != old.get(u, "")
    }
    if case in ("flight", "B", "divert", "blank"):
        name = "last" if case == "B" else "blank" if case == "blank" else "flight"
        v = N if case == "divert" else X
        assert {str(u): w for u, w in suffix.items()} == CHALLENGE[
            f"{sense}/{name}/{v}"
        ]["suffix"]
    # A physical collector writes no working receipt. Preserve its payer's
    # last issue and verify the deposited unit in the native drain counter.
    collector = None
    working_suffix = suffix.copy()
    for u, words in suffix.items():
        for index, code in enumerate(bytes.fromhex(words)):
            if code >= 3 or bank.near[ids[u], code] != bank.a.sink:
                continue
            v = LAB["peers"](u)[code]
            assert not DRIVE["READ"]["working"](v) and collector is None
            assert index == len(words) // 2 - 1
            collector = [u, v, code, None]
            working_suffix[u] = words[:-2]
    assert int(bank.stock[bank.a.sink]) - earlier_drain == int(collector is not None)
    paid = DRIVE["READ"]["path_of"](working_suffix, X) if suffix else []
    if collector:
        assert paid[-1] == collector[0] and case == "direct"
    assert not paid or paid[:2] == [X, L]
    return dict(
        origin=origin,
        science=encoded,
        openingX=[int(s[ids[X]]), int(h[ids[X]])],
        openingR=[int(s[ids[R]]), int(h[ids[R]])],
        before=baseline,
        capture=local_capture,
        paired=paired,
        admitted=admitted,
        suffix=suffix,
        collector=collector,
        final=local(),
        clear=prices(),
    )


def take(width):
    return {
        "rows": {
            f"{sense}/{case}": one(width, sense, case)
            for sense in (-1, 1)
            for case in CASES
        }
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = take(3)
    assert result == take(4)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "catch_origin.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "16 source settings on both physical collars, 80 paid relay inquiries per collar, and unrestricted challenges reproduced."
    )
