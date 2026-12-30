"""Cross-calibrate the later residue pair against observed stock prices and inverse commands."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRICES = HERE.parents[1] / "outlet_zeros/anchor_probe"
A = run_path(str(PRICES / "read.py"))
R = run_path(str(HERE.parent / "read.py"))
S = run_path(str(HERE / "sector.py"))
CREW = "NWPZ"


def signed_prices(label, installed, selected):
    panel = A["load"](PRICES / "books.json.gz")[label]
    early = A["load"](PRICES / "early.json.gz")[label]
    assert early["flight"] == panel["flight"][:7]

    def bills(row):
        u, name = row.split("/")
        at = None if name == "blank" else A["SITES"][u if name == "catch" else name]
        return A["verify_trial"](
            (panel["trials"] | early["trials"])[row], panel["graph"], at
        )[0]

    prices = {}
    # Apply both separately established gain vectors to the same nine outlet columns.
    for source in CREW:
        key = "P/Z" if source == "Z" else source + "/catch"
        raw = bills(key)
        parked = bills(key[0] + "/blank")
        delta = [x - y for x, y in zip(raw, parked, strict=True)]
        assert sum(delta) == len(A["SCORED"]) == 2466
        ab = tuple(
            F(A["vec_value"](delta, gain), len(A["SCORED"]))
            for gain in (installed, selected)
        )
        assert all(x.denominator == 1 for x in ab)
        prices[source] = tuple(map(int, ab))
    return prices


def check():
    _, old = A["R"]["standards"]()
    _, equal = A["calibration"]()
    installed = [old.get(u, 0) for u in A["OUT"]]
    commands = R["get"](HERE.parent / "current.json.gz")
    for label, book in commands.items():
        prices = signed_prices(label, installed, [3 * t for t in equal])
        assert prices == {"N": (0, 0), "W": (0, -1), "P": (-1, 0), "Z": (1, 1)}
        gains = {}
        for s in CREW:
            a, b = prices[s]
            alpha, beta = S["direct"](s)
            assert ((3 + 2 * (a + b)) % 18, (a - b) % 3) == (alpha, beta)
            contrast = R["audit"](book["stops"][s], R[s], True)[R["BUY"][R["P"]]]
            gains[s] = a % 3, (1 - contrast) % 3, b % 3
            assert gains[s] == tuple((alpha + j * beta) % 3 for j in (-1, 0, 1))
        print(label, "signed, inverse normalized, equal-job (modulo three)", gains)
        assert set(gains["P"]) == {0, 1, 2}
        print("Signed inputs", prices)
    return prices


if __name__ == "__main__":
    assert __debug__
    check()
