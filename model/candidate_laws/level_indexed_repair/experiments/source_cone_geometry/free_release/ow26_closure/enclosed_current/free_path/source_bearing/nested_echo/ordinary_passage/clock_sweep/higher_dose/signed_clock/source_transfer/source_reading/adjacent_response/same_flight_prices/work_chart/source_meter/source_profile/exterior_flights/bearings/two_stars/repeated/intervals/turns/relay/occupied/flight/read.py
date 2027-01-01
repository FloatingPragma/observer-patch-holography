"""Check the equal-flight region on both occupied short-return preparations."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OCC = run_path(str(HERE.parent / "read.py"))
PILOT = OCC["PILOT"]
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
SOLVER = EXPERIMENTS / ("collective_current/phase_transport/paired_clock/"
                        "period_bounds/dispatch/rate_error/equal_flights.py")
exact = run_path(str(SOLVER))["exact"]
N = OCC["N"]


def region(fit):
    """Take p, q, handling and flight in integer units. Only the vertices allow ties."""
    def test(p, q, h, d, strict=True):
        times = {(7, 2+6*j): j*p for j in range(N+1)}
        times.update({(16, 2+6*j): j*q+h+d for j in range(87)})
        slack = (d, h, h+N*(q-p), p-h-2*d, p-h-2*d-(N-1)*(q-p))
        assert min(slack) >= 0 and (min(slack) > 0) == strict
        assert fit(times, d, strict)
        return F(h, q), F(h+2*d, p)

    for vertex in ((1, 1, 0, 0), (1, 1, 1, 0), (N, N-1, N, 0),
                   (N-1, N, 0, 0), (2, 2, 0, 1)):
        test(*vertex, strict=False)
    assert test(12, 12, 4, 2) == (F(1, 3), F(2, 3))
    assert test(12, 12, 2, 3) == (F(1, 6), F(2, 3))
    w, z = test(10000, 9980, 9984, 3)
    assert w == F(9984, 9980) > 1 and z == F(999, 1000)


def shapes(books, sent, fit):
    """Rotate the first complete issue triples to 012. Leave receipts in priority order."""
    assert books[7][:440] == bytes([5])+bytes([1, 2, 0, 3, 4, 5])*N+bytes([1])
    assert books[16][:518] == bytes([3, 2])+bytes([3, 4, 5, 0, 1, 2])*86
    assert books[18][:26] == bytes([4, 5])+bytes([2, 0, 1, 3, 4, 5])*4
    for j in (0, 6):
        assert sent[7, 8+j] == (16, 3+j) and sent[16, 8+j] == (7, 12+j)
        assert sent[7, 9+j] == (18, 12+j) and sent[18, 16+j] == (7, 13+j)

    for T, phases in PILOT["GRIDS"]:
        _, a, v, r, s, t = phases
        b, c, k, f = v-a, r-v, s-r, T-t
        assert t-s == b > a
        via16 = s-(T-r+v)
        via18 = t-a-(T-r+a)
        assert via16 == c-b-f == 5 and via18 == c+b-a-f == 8
        assert via18-via16 == 2*b-a
        # In half slots, a payment takes via16. Leave the phase at 18 free.
        times = {}
        for u, stop, rotate, origin in ((7, 440, 1, -2*T), (16, 518, 0, via16-2*r)):
            previous = -1
            for j, raw in enumerate(books[u][:stop], 1):
                code = (raw-rotate) % 3 if raw < 3 else raw
                if code <= previous:
                    origin += 2*T
                times[u, j] = origin+2*phases[code]
                previous = code
        assert times[7, 2] == 0 and times[16, 1] == via16
        assert fit(times, via16, True)


def check():
    data = OCC["load"](HERE.parent, OCC["DIGEST"])
    payments = 0
    for label in ("3,3,0,0,0", "4,0,1,0,1"):
        books, sent = PILOT["replay"](data[label], "pilot", amount=2)
        assert sent[7, 4] == (0, 1) and sent[0, 2] == (7, 5)
        for j in range(N+1):
            assert sent[7, 2+6*j] == (16, 1 if j == 0 else 6*j-3)
            if j < N:
                assert sent[16, 2+6*j] == (7, 6+6*j)
        _, incoming, todo = OCC["BASE"]["project"](books, sent, (7, 16))

        def fit(times, d, strict):
            return exact(todo, times, sent, incoming, d, strict)

        region(fit)
        shapes(books, sent, fit)
        payments += len(sent)
    assert payments == 73908 and N == 73
    return {"payments": payments, "vertices_per_source": 5, "flight_threshold": str(F(1, 2*N+2))}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
