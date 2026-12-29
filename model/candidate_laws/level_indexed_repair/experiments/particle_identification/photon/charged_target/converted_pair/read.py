"""Decode the two deposits, three readers and local standards on the measured cuts."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "recoil_spectrum/read.py"))
load, peers, inbound, ticket = (
    BASE[key] for key in ("load", "peers", "inbound", "ticket")
)
T, B, A = BASE["T"], BASE["B"], BASE["A"]
D, N, U, W = 32676894, 32676893, 32676889, 32676868
PROBES = (T, B, D, N)
ORDERS = {"N-T-D": (N, T, D), "N-D-T": (N, D, T), "T-D-N": (T, D, N)}
STANDARDS = {"positive": [T], "negative": [D], "both": [T, D], "work": [N], "off": []}
LIVE = {"flight", "last", "capture"}


def panel(raw):
    """Measure the holding from free payments to refusal and the rescue price."""
    result = {}
    for u, (free, rescue, last) in zip(PROBES, raw, strict=True):
        assert rescue in (1, 2) and (not free or rescue == 1)
        attempts = free + [last]
        h = attempts[0][0]
        for j, pair in enumerate(attempts):
            side = (h + j) % 3
            assert pair == ticket(u, peers(u)[side])
        result[u] = (len(free) + 2 - rescue, h)
    return result


def nonzero(residue):
    return {u: n % 3 for u, n in residue.items() if n % 3}


def reporter_rows(raw, state, science_clocks):
    records = {}
    assert raw.keys() == ORDERS.keys()
    for name, order in ORDERS.items():
        cut = state.copy()
        clocks = science_clocks.copy()
        paid = {}
        for u, report in zip(order, raw[name], strict=True):
            n, h = cut[u]
            if n == 0:
                assert report is None
                cut[u] = (1, h)
                paid[u] = None
                continue
            v = peers(u)[h]
            cut[u] = (n, (h + 1) % 3)
            if v in cut:
                m, k = cut[v]
                cut[v] = (m + 1, k)
            clocks[v] += 1
            assert report == [*ticket(u, v), clocks[v]]
            paid[u] = (v, clocks[v])
        records[name] = paid
    return records


def audit(case, row, path, q, offsets):
    opening = panel(row["opening"])
    assert opening == {
        T: (1, peers(T).index(B)),
        B: (int(case not in STANDARDS), peers(B).index(T)),
        D: (int(case != "capture"), peers(D).index(N)),
        N: (0, peers(N).index(W)),
    }
    state = opening.copy()
    signed, work, clocks = Counter(), Counter(), Counter()
    grants = STANDARDS.get(
        case, [] if case == "blank" else [B if case == "last" else 1940]
    )
    for u in grants:
        signed[u] += q.get(u, 0)
        work[u] += 1
        if u in state:
            n, h = state[u]
            state[u] = (n + 1, h)
    assert sum(signed.values()) % 3 == {"positive": 1, "negative": 2}.get(case, 0)

    def pay(u, v):
        if u in state:
            n, h = state[u]
            assert n >= 2 and peers(u)[h] == v
            state[u] = n - 1, (h + 1) % 3
        if v in state:
            n, h = state[v]
            state[v] = n + 1, h
        work[u] -= 1
        work[v] += 1
        signed[u] -= q.get(v, 0)
        signed[v] += q.get(v, 0)
        clocks[v] += 1

    def observe(raw):
        assert panel(raw) == state
        local = {}
        for u, (n, h) in state.items():
            orig, k = opening[u]
            local[u] = q.get(u, 0) * (n - orig) + offsets[u][h] - offsets[u][k]
            assert n - orig == work[u]
        assert nonzero(local) == nonzero(signed)
        return nonzero(local)

    for u, v in zip(path, path[1:]):
        pay(u, v)
    if case in LIVE:
        assert not row["suffix"]
        assert observe(row["cuts"][0]) == {B: 2, T: 1}
        expected = [(T, B, {B: 2, T: 1}), (B, D, {D: 2, T: 1})]
        if case != "capture":
            expected.append((D, N, {D: 2, T: 1}))
        for (u, v, delta), pair, cut in zip(
            expected, row["steps"], row["cuts"][1:], strict=True
        ):
            assert pair == ticket(u, v)
            pay(u, v)
            assert observe(cut) == delta
    else:
        assert not row["cuts"] and "steps" not in row
        # These direct standards can make two disjoint autonomous payments.
        edges = []
        if T in grants:
            edges.append((T, B))
        if D in grants:
            edges.append((D, N))
        tapes = defaultdict(bytearray)
        for u, v in edges:
            a, b = ticket(u, v)
            tapes[u].append(a)
            tapes[v].append(b)
            pay(u, v)
        assert row["suffix"] == {str(u): t.hex() for u, t in tapes.items()}
    final_q = observe(row["final"])
    expect_q = (
        {T: 1, D: 2}
        if case in LIVE or case == "both"
        else ({T: 1} if case == "positive" else {D: 2} if case == "negative" else {})
    )
    assert final_q == expect_q
    net = {u: n for u, n in work.items() if n}
    net_ids = {
        "flight": [N],
        "last": [N],
        "capture": [D],
        "miss": [2011],
        "blank": [],
        "positive": [B],
        "negative": [N],
        "both": [B, N],
        "work": [N],
        "off": [],
    }
    assert net == Counter(net_ids[case])
    assert all(n in (0, 1) for n, h in state.values())
    return state, reporter_rows(row["reports"], state, clocks)


def main():
    db = load(HERE / "books.json.gz")
    original = load(HERE.parent / "recoil_spectrum/books.json.gz")
    charge = load(HERE.parents[2] / "charge/books.json.gz")
    q, offsets = BASE["BASE"]["CHARGE"]["calibrate"](charge)
    assert [q.get(u, 0) for u in (1940, T, B, D, N)] == [0, 1, 0, 2, 0]
    keys = set()
    assert set(db["prefixes"]) == {
        f"{s}/{k}" for s in (1, -1) for k in ("flight", "last", "miss")
    }
    for turn in (1, -1):
        paths = {}
        for k, prior in (("flight", "flight"), ("last", "direct"), ("miss", "miss")):
            raw = db["prefixes"][f"{turn}/{k}"]
            assert raw == original["prefixes"][f"{turn}/{B}/{prior}"]
            path = BASE["decode_prefix"](raw, B if k == "last" else 1940)
            if k == "miss":
                assert path[-1] == 2011 and T not in path
            else:
                assert path[-2:] == [B, T] and all(q.get(u, 0) == 0 for u in path[:-1])
            paths[k] = path
        states, records = {}, {}
        for case in sorted({*LIVE, *STANDARDS, "blank", "miss"}):
            key = f"{turn}/{case}"
            keys.add(key)
            row = db["cases"][key]
            if case in LIVE:
                old = original["trials"][
                    f"{turn}/{B}/{B}/0/{'direct' if case == 'last' else 'flight'}"
                ]
                assert row["steps"][:2] == [old["payout"], old["reply"]]
            states[case], records[case] = audit(
                case,
                row,
                paths.get(case, paths["flight"] if case == "capture" else []),
                q,
                offsets,
            )
        assert states["flight"] == states["last"]
        for u in (T, D, N):
            assert states["flight"][u] == states["both"][u]
            assert states["capture"][u] == states["positive"][u]
        assert states["flight"][B] != states["both"][B]
        assert records["flight"] == records["last"] == records["both"]
        assert records["capture"] == records["positive"]
        assert records["miss"] == records["blank"] == records["off"]
        for case, report in records.items():
            early = report["N-T-D"]
            assert early == report["N-D-T"]
            assert (early[T][0] == A) == (case in LIVE or case in ("positive", "both"))
            assert (early[D][0] == U) == (
                case in ("flight", "last", "both", "negative")
            )
            assert early[N] == (
                (W, 1)
                if case in ("flight", "last", "both", "negative", "work")
                else None
            )
            assert all(
                item == (v, 1)
                for item, v in ((early[T], A), (early[D], U))
                if item[0] == v
            )
            # The grant for D's test can itself fill N before N is tested.
            assert report["T-D-N"][N] == (W, 1)
    assert set(db["cases"]) == keys
    print(
        "One 1940 grant: +1 at T, −1 at D, one spendable unit at N, on both optical senses."
    )
    print(
        "A, U and W each hear the positive test on credit one. Both local sign grants match all three reports."
    )
    print(
        "Direct N alone buys W. An initially vacant D stops the work; on a blank a D-before-N assay itself funds W."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
