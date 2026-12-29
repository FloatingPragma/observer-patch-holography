"""Read the two-ended work payments and the sign inventory on each retained cut."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
FIELD = runpy.run_path(str(PI / "joint/collective_field/read.py"))
load, merge, tickets, hands, price, meter, signed = (
    FIELD[k] for k in ("load", "merge", "tickets", "hands", "price", "meter", "signed")
)


def check(group, extra, office, rows, roster, q, offsets, prior):
    s, u, t, b, w, z, p, r, y, e = group
    ell = extra[1]
    sign = signed(q[s])
    assert len(set(group + extra + office)) == len(group + extra + office) == 21
    assert signed(q[w]) == sign == -signed(q[t]) and abs(sign) == 1
    assert all(not q.get(j, 0) for j in [u, b, z, p, r, y, e, *extra, *office])
    assert len(extra) == 4 and all(
        v in roster[str(a)][0] for a, v in zip([p] + extra, extra + [r])
    )
    assert set(rows) == {
        f"{route}/{mode}"
        for route in ("long", "short")
        for mode in ("pass", "vacant", "off")
    }
    assert rows["short/pass"]["science"]["frames"] == [
        frame["entries"] for frame in prior["cuts"]
    ]
    short = rows["short/pass"]["science"]
    prefix = short["frames"][: short["cuts"]["T"]["at"]]
    loaded = rows["long/pass"]["science"]
    interrupted = rows["long/vacant"]["science"]
    resumed = rows["long/vacant"]["repairs"]["replace"]
    assert interrupted["frames"] + resumed["frames"] == loaded["frames"]
    assert resumed["cuts"]["W"]["panel"] == loaded["cuts"]["W"]["panel"]
    assert resumed["closing"] == loaded["closing"]
    assert (
        rows["short/pass"]["science"]["frames"]
        == rows["short/vacant"]["science"]["frames"]
    )
    baseline = None
    for name, row in rows.items():
        route, mode = name.split("/")
        long, gap, blank = route == "long", mode == "vacant", mode == "off"
        sci = row["science"]
        start = Counter([s, u, b, w, z, p, r, y, *extra])
        if gap:
            start[ell] -= 1
            start[office[0]] += 1
        first = hands(row["opening"]["doors"], roster, set(offsets))
        # All openings share the same actual calibrated inventory, even though P's door
        # selects a different route and the absorbing arm parks L's resident elsewhere.
        absolute = {
            j: signed(q.get(j, 0) * start[j] + val[first[j]])
            for j, val in offsets.items()
        }
        if baseline is None:
            baseline = absolute
        assert absolute == baseline
        expected_sites = {t, b, w, e, p, *extra}

        def panel(raw, stock, ledger):
            surveyed = hands(raw["doors"], roster, set(offsets))
            assert set(map(int, raw["work"])) == expected_sites
            for key, book in raw["work"].items():
                site = int(key)
                n, h = price(book, roster, site)
                assert n == stock[site] and (site not in offsets or h == surveyed[site])
            measured = {
                j: signed(
                    q.get(j, 0) * (stock[j] - start[j])
                    + val[surveyed[j]]
                    - val[first[j]]
                )
                for j, val in offsets.items()
            }
            assert {j: v for j, v in measured.items() if v} == {
                j: signed(k) for j, k in ledger.items() if signed(k)
            }

        panel(row["opening"], start, {})
        for k, j in enumerate(extra):
            n, h = price(row["opening"]["work"][str(j)], roster, j)
            assert n == 1 - int(gap and j == ell)
            assert roster[str(j)][0][h] == (extra + [r])[k + 1]
        stock = start.copy()
        ledger = Counter()

        def advance(block, grants, frames, roles):
            assert block["grants"] == grants and block["frames"] == frames
            stock.update(grants)
            ledger.update({j: v * q.get(j, 0) for j, v in Counter(grants).items()})
            assert set(block["cuts"]) == set(roles)
            cuts = {c["at"]: key for key, c in block["cuts"].items()}
            assert len(cuts) == len(roles)
            for i, frame in enumerate(frames, 1):
                paid = tickets(frame, roster)
                for (a, v), n in paid.items():
                    assert n > 0 and v in roster[str(a)][0] and v // 2 % 257 != 139
                    stock[a] -= n
                    stock[v] += n
                    ledger[a] -= n * q.get(v, 0)
                    ledger[v] += n * q.get(v, 0)
                on_track = (
                    grants == [s, u, u, u, u] and i > len(prefix)
                ) or grants == [ell]
                if on_track:
                    ((a, v),) = paid
                    assert paid[a, v] == 1
                    absorbed = (v == ell and gap) or v == e
                    assert {j: n for j, n in stock.items() if n > 1} == (
                        {} if absorbed else {v: 2}
                    )
                    holder = t if (a, v) == (t, b) else w if v in (w, e) else b
                    assert {j: signed(k) for j, k in ledger.items() if signed(k)} == {
                        holder: sign
                    }
                if i in cuts:
                    role = cuts[i]
                    demand, carrier, owner = roles[role]
                    assert paid == {demand: 1}
                    assert {j: v for j, v in stock.items() if v > 1} == (
                        {} if carrier is None else {carrier: 2}
                    )
                    assert {j: signed(k) for j, k in ledger.items() if signed(k)} == {
                        owner: sign
                    }
                    panel(block["cuts"][role]["panel"], stock, ledger)
            panel(block["closing"], stock, ledger)
            assert all(0 <= n <= 1 for n in stock.values())

        if blank:
            advance(sci, office[2:], [], {})
            assert not row["repairs"] and all(start[j] == 0 for j in office[2:])
            continue
        assert sci["frames"][: len(prefix)] == prefix
        chain = [t, b, t, z, p] + (extra if long else []) + [r, y, b, w, e]
        if long and gap:
            chain = chain[: chain.index(ell) + 1]
        travel = sci["frames"][len(prefix) :]
        assert [tickets(f, roster) for f in travel] == [
            {(a, v): 1} for a, v in zip(chain, chain[1:])
        ]
        roles = {"T": ((u, t), t, t)}
        if long:
            roles["L"] = ((extra[0], ell), None if gap else ell, b)
        if not (long and gap):
            roles["W"] = ((b, w), w, w)
        advance(sci, [s, u, u, u, u], prefix + travel, roles)
        assert {j: signed(k) for j, k in ledger.items() if signed(k)} == {
            (b if long and gap else w): sign
        }
        assert stock[e] == int(not (long and gap))
        if not (long and gap):
            local, _ = FIELD["read_books"](merge(sci["frames"]), roster)
            assert local[b] == [
                ("in", t, 0),
                ("out", t, 0),
                ("in", y, 0),
                ("out", w, 0),
            ]
            assert local[w] == [("in", b, 0), ("out", e, 0)]
            loop = chain[1:-2]
            assert loop[0] == loop[-1] == b and len(loop) - 1 == (10 if long else 6)
            for j in extra:
                if long:
                    k = chain.index(j)
                    assert local[j] == [
                        ("in", chain[k - 1], 0),
                        ("out", chain[k + 1], 0),
                    ]
                else:
                    assert not local.get(j)
            assert not row["repairs"]
            continue
        assert set(row["repairs"]) == {"park", "replace"}
        stopped_stock, stopped_ledger = stock.copy(), ledger.copy()
        for restore, dst in (("park", office[1]), ("replace", ell)):
            stock, ledger = stopped_stock.copy(), stopped_ledger.copy()
            rep = row["repairs"][restore]
            expected = (
                loaded["frames"][len(sci["frames"]) :] if restore == "replace" else []
            )
            roles = {"W": ((b, w), w, w)} if expected else {}
            advance(rep, [dst], expected, roles)
            assert stock[e] == int(restore == "replace")
    return sign


def main():
    data = load(HERE / "books.json.gz")
    old = load(PI / "charge/transfer/second/books.json.gz")
    ref = load(PI / "joint/recurring_charge/books.json.gz")
    assert old["guides"] == data["guides"] and len(data["runs"]) == 2
    for priority, run in enumerate(data["runs"]):
        roster = run["roster"]
        q, offsets = meter(roster, ref["support"], ref["reporters"])
        assert len(q) == 36 and len(offsets) == 85
        signs = Counter()
        for i, (group, extra, arms) in enumerate(
            zip(data["guides"], data["detours"], run["arms"], strict=True)
        ):
            signs[
                check(
                    group,
                    extra,
                    data["office"],
                    arms,
                    roster,
                    q,
                    offsets,
                    old["cases"][f"{i}/{priority}/full"],
                )
            ] += 1
        assert signs == {-1: 3, 1: 3}
    print(
        "T to W: 8 or 12 paid tasks; same sign and one immediately payable task at both endpoints."
    )
    print(
        "Vacant L on the long route saves one grant and ends the flight. One local replacement restores all seven remaining payments; a parked grant restores none."
    )
    print(
        "72 exposures, 24 continuations, 6 guides, two priorities. All local price and 85-door challenges agree."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
