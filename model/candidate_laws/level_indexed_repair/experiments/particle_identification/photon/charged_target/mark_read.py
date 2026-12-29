"""Read the dated science bit and paid close at T, independently of source labels."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
REFERENCE = runpy.run_path(str(HERE / "read.py"))
load, route, neighbours, inbound = (
    REFERENCE[k] for k in ("load", "path_of", "neighbours", "inbound")
)
A, B, T = 32676979, 32676891, 32676884
MARKER, CLOSE, GATE = 2038, 32676887, 2011


def main():
    books = load(HERE / "mark.json.gz")
    earlier = load(HERE / "held.json.gz")
    assert len(books) == 108
    for donor in (A, B):
        for sign in (-1, 0, 1):

            def observation(turn, arm, on):
                return books[f"{donor}/{turn}/{sign}/{arm}/{on}"]

            for turn in (1, -1):
                for arm in ("flight", "miss", "direct", "blank", "relay"):
                    if arm == "relay" and turn < 0:
                        continue
                    ref = "flight" if arm == "relay" else arm
                    old = earlier[str(donor)]["trials"][f"{turn}/{sign}/{ref}"][
                        "science"
                    ]
                    path = route(old, donor if arm == "direct" else 1940)
                    if arm == "relay":
                        assert path[:3] == [1940, 2035, MARKER]
                        path = path[2:]
                    for on in (0, 1):
                        tape, closing, targ = observation(turn, arm, on)
                        octets = bytes.fromhex(tape)
                        assert len(octets) == 2 * (len(path) - 1)
                        marked = {MARKER} if on else set()
                        received, local = [], []
                        gatebit = None
                        for u, v, op, inc in zip(
                            path[:-1], path[1:], octets[::2], octets[1::2], strict=True
                        ):
                            flag = int(u in marked)
                            assert divmod(op, 8) == (flag, neighbours(u).index(v))
                            assert divmod(inc, 8) == (flag, 3 + inbound(v).index(u))
                            if flag:
                                marked.add(v)
                            if v == GATE:
                                gatebit = flag
                            if u == T:
                                local.append(op)
                            if v == T:
                                received.append((u, flag))
                                local.append(inc)
                        if arm in ("miss", "blank"):
                            assert not received
                            if arm == "miss":
                                assert path[-1] == GATE and gatebit == on * int(
                                    turn == 1
                                )
                        else:
                            assert received == [
                                (
                                    donor,
                                    on * int(arm in ("flight", "relay") and turn == 1),
                                )
                            ]
                            assert path[-2:] == [T, {-1: CLOSE, 0: B, 1: A}[sign]]
                        for i, (op, inc) in enumerate(closing):
                            flag = int(CLOSE in marked)
                            v = neighbours(CLOSE)[op % 8]
                            assert op // 8 == flag and divmod(inc, 8) == (
                                flag,
                                3 + inbound(v).index(CLOSE),
                            )
                            if flag:
                                marked.add(v)
                            assert (v == T) == (i == len(closing) - 1)
                            if v == T:
                                local.append(inc)
                        assert closing and bytes(local).hex() == targ
            # Every local word, through the paid close, is compared.
            assert observation(1, "flight", 1)[2] == observation(1, "relay", 1)[2]
            assert observation(1, "flight", 1)[2] != observation(-1, "flight", 1)[2]
            assert observation(1, "flight", 0)[2] == observation(-1, "flight", 0)[2]
            assert observation(-1, "flight", 1)[2] == observation(-1, "direct", 1)[2]
    print(
        "Marker installed: T resolved 6/6 positive and 6/6 negative open flights; its two senses tie with the marker removed."
    )
    print(
        "All closed shutters kept the flight out of T. All direct hits had zero payload. All 6 relay substitutions reproduced T's marked book with 1940 off."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
