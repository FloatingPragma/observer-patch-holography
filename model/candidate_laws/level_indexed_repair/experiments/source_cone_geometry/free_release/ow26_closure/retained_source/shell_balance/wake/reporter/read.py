"""Decode only the exterior replies, then audit the predicted routes and independent prices."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))


def decode(books, receivers, codes):
    """Positive incoming reading only; donor and interior books are unavailable."""
    decoded = []
    for home, target in receivers.items():
        for w in bytes.fromhex(books.get(str(home), "")):
            if 3 <= w % 8 < 6:
                assert w // 8 == codes[target]
                decoded.append(target)
    assert len(decoded) == 1
    return decoded[0]


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    bench, depth = LAB["inputs"]()
    a, b, c = data["homes"]
    left, right = data["witnesses"]
    assert a == 7 and b == 25 and left == 124 and str(right).endswith("364114")
    receivers = {left: b, right: c}
    routes = Counter()
    assert not data["collectors"]
    quiet = {h for h, item in bench.items() if item[0]} | {a}
    menu = {}
    for origin in depth:
        trail = LAB["predict"](bench, quiet.copy(), {}, origin)
        if (
            trail
            and trail[-1][1] in (b, c)
            and depth[origin] < 6
            and all(depth.get(v, 6) < 6 for _, v in trail)
        ):
            menu[origin] = trail[-1][1]
    assert set(menu) == {int(s) for s in data["rows"]} and len(menu) == 8
    silent = {"words": {}, "loss": 0}
    assert data["no_trigger"] == silent
    for donor, target in menu.items():
        row = data["rows"][str(donor)]
        other = c if target == b else b
        for mounting, shots in row.items():

            def edges(key, origin):
                return LAB["FLIGHT"](
                    origin, shots[key], data["roster"], data["collectors"]
                )

            phase = {} if mounting == "original" else {b: 1, c: 1}
            loaded = quiet.copy()
            for name, origin, cut in (
                ("formation", donor, "formed"),
                ("reply", target, "replied"),
                ("probe", 115, "probed"),
            ):
                chain = edges(name, origin)
                assert [(u, v) for u, v, _ in chain] == LAB["predict"](
                    bench, loaded, phase, origin
                )
                if name == "formation":
                    assert chain[-1][1] == target
                    assert [v for _, v, _ in chain if v in (b, c)] == [target]
                local_prices = {
                    h: LAB["quote"](shots["prices"][cut], h, data["roster"])
                    for h in (a, b, c, left, right)
                }
                if cut == "formed" or mounting == "turned":
                    assert (
                        local_prices[target] == 1
                        and local_prices[other] == 2
                        and local_prices[a] == 1
                    )
                else:
                    assert all(local_prices[h] == 1 for h in (a, b, c))
            assert shots["idle"] == shots["wrong"] == silent
            assert edges("off", 115) == [(115, 124, 0)]
            if mounting == "original":
                assert edges("reply", target)[-1][1] == other
                if target == c:
                    assert edges("reply", c) == [(c, 2, 0), (2, b, 0)]
                continue
            unmarked = [(u, v) for u, v, _ in edges("reply", target)]
            receiver = left if target == b else right
            assert len(unmarked) == 5 and unmarked[-1][1] == receiver
            assert edges("probe", 115) == [(115, 118 if target == b else 124, 0)]
            for key, codes in (
                ("reply", {b: 0, c: 0}),
                ("tagged", {b: 2, c: 4}),
                ("swapped", {b: 4, c: 2}),
            ):
                assert decode(shots[key]["words"], receivers, codes) == target
                assert edges(key, target) == [
                    (u, v, codes[target]) for u, v in unmarked
                ]
            assert shots["clocks"]["formed"][str(receiver)] == 0
            assert shots["clocks"]["replied"][str(receiver)] == 1
            assert shots["clocks"]["formed"][str(target)] == 1
            routes[target] += 1
    assert routes == {b: 4, c: 4}
    print(
        "Blind exterior readings recovered B and C on all eight donors, ordinary and swapped marks."
    )
    print(
        "Local prices survive the turned readout and subsequent probe; original readout fills the vacancy."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
