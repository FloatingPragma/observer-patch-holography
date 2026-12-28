"""Read native peer marks and first-pair pages at 45 and 66 without editing their service."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "shared"
sys.path.insert(0, str(SHARED))
from relay import (  # noqa: E402
    NO,
    YES,
    RELAY,
    Settlement,
    advance_reserved,
    grants,
    np,
    observations,
    prepare,
    reserve,
    switches,
)


def decode(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def instrument(opening):
    p = np.arange(opening.sink + 1, dtype=np.int32)
    p[[0, 1, 66, 67]] = [66, 67, 0, 1]
    names = opening.names.copy()
    names[0], names[33] = names[33], names[0]
    order = opening.priority[p]
    graph = replace(
        opening,
        names=names,
        sources=p[opening.sources].tolist(),
        bea=int(p[45]),
        near=p[opening.near[p]],
        priority=np.where(order < 0, -1, p[order]),
        stock=opening.stock[p],
        hand=opening.hand[p],
        active=opening.active[p],
        mask=opening.mask[p],
    )
    for home in np.flatnonzero(opening.active):
        assert graph.address(int(p[home])) == opening.address(int(home))
    return graph, p


def route(bank, base, p):
    """Hash the absolute ordered post-branch contact words at every changed home."""
    hsh = sha256()
    delta = bank.credit + bank.debit - base.credit - base.debit
    changed = sorted(int(p[h]) for h in np.flatnonzero(delta))
    for h in changed:
        raw = np.frombuffer(observations(bank, base, p[h]), dtype=np.uint8) & 7
        for item in (h, int(base.credit[p[h]]), int(base.debit[p[h]]), len(raw)):
            hsh.update(item.to_bytes(8, "big"))
        hsh.update(raw.tobytes())
    return hsh.hexdigest()


def source(root, p, inputs, mode):
    bank = reserve(root, inputs)
    advance_reserved(bank, inputs, limit=1)
    relay = p[RELAY]
    while bank.credit[relay] == root.credit[relay]:
        assert not bank.settled
        advance_reserved(bank, limit=1)
    w = next(w for w in observations(bank, root, relay) if w % 8 >= 3)
    payer = int(p[bank.priority[relay, w % 8 - 3]])
    assert payer == 235
    if mode != "disabled":
        bank.mask[relay] |= YES if (payer == 151) != (mode == "inverted") else NO
    advance_reserved(bank)
    assert bank.settled
    return bank


def echo(base, p, extra, mode, meter=True):
    home, end = int(p[45]), int(p[66])
    b = reserve(base, [home] + [end] * extra)
    pair_index = 0
    pair_label = 3
    if mode in ("page", "guard"):
        assert not np.any(b.mask & 3) and not np.any(b.page[:, 0])
        b.mask[home] |= 1
        if mode == "page" or b.mask[end] == 0:
            assert mode != "guard" or b.mask[home] == 1
            b.mask[end] |= 2
        else:
            assert b.mask[end] in (8, 16) and b.mask[home] == 1 + b.mask[end]
        if mode == "guard":
            pair_label = 1 | int(b.mask[end])
            pair_index = {3: 0, 9: 2, 17: 3}[pair_label]
    gates = {}
    follow = None
    todo = [home]
    fired = False
    while todo or not b.settled:
        before = {h: int(b.credit[h]) for h in (home, end)}
        words_before = {h: int(b.debit[h] + b.credit[h]) for h in (home, end)}
        if meter:
            page_before = int(b.page[home, pair_index])
        advance_reserved(b, todo, limit=1)
        todo = []
        # 45 arms this gate on its own paid issue. The first post-launch half
        # commits its issue and the matching receipt before this detector acts.
        if (
            mode == "guard"
            and not b.mask[home] & 4
            and b.debit[home] > base.debit[home]
        ):
            assert int(b.debit[home]) - int(base.debit[home]) == 1
            assert int(b.words(home)[-1]) % 8 == 0 and b.sent[home, 0] == 639
            b.mask[home] |= 4
        if meter and follow is None and 45 in gates and b.sent[home, 0] == 640:
            received = b.words(end)[words_before[end] :]
            by = [
                before[end] + sum(w % 8 >= 3 for w in received[: i + 1])
                for i, w in enumerate(received)
                if w % 8 >= 3 and b.priority[end, w % 8 - 3] == home
            ]
            assert len(by) == 1
            follow = dict(
                at=int(by[0]),
                acknowledgement=int(b.ack[pair_index]),
                previouslyOfferedPage=unpack_page(int(b.offer[pair_index]), p),
                actualPageAt45=unpack_page(page_before, p),
                pageAt66=unpack_page(int(b.page[end, pair_index]), p),
            )
        for h, who, peer, side, ordinal in (
            (end, 66, home, 0, 639),
            (home, 45, end, 2, 651),
        ):
            if who in gates or b.credit[h] == before[h]:
                continue
            latest = b.words(h)[words_before[h] :]
            if not any(w % 8 >= 3 and b.priority[h, w % 8 - 3] == peer for w in latest):
                continue
            assert b.sent[peer, side] == ordinal
            credits = [
                before[h] + sum(u % 8 >= 3 for u in latest[: i + 1])
                for i, w in enumerate(latest)
                if w % 8 >= 3 and b.priority[h, w % 8 - 3] == peer
            ]
            assert len(credits) == 1
            at = int(credits[0])
            report = {
                "at": at,
                "writerCredit": int(b.credit[peer]),
                "mask": int(b.mask[h]),
            }
            if meter:
                local_side = int(h == b.a.bea)
                report.update(
                    front=int(b.front[local_side, at - 1]),
                    direct=int(b.direct[1 - local_side]),
                    previousOwnMarkReturned=int(b.direct[2 + local_side]),
                    lastPeerMarkCarried=int(b.known[h, 1 - local_side]),
                    pairLabel=pair_label,
                    page=unpack_page(int(b.page[h, pair_index]), p),
                )
                if who == 45:
                    report["pageBeforeReceipt"] = unpack_page(page_before, p)
            gates[who] = report
            if who == 66:
                assert at == 1946 and int(b.credit[home]) == 1911
                todo = [end] * extra
                fired = True
    assert b.settled and fired and gates[45]["at"] == 1912
    if meter:
        assert follow is not None
        gates[66]["nextDirectReceipt"] = follow
        if mode == "guard":
            assert gates[45]["pageBeforeReceipt"] is None
            assert follow["acknowledgement"] == follow["at"]
            assert (
                follow["previouslyOfferedPage"]
                == follow["actualPageAt45"]
                == follow["pageAt66"]
                == [66, 1946]
            )
    return gates, route(b, base, p)


def unpack_page(code, p):
    if code == 0:
        return None
    credit, author = divmod(code, 1 << 32)
    return [int(p[author - 1]), credit]


def collect():
    old = decode(HERE.parent / "books-202-1500.json.gz")
    archived = decode(SHARED / "relay-books.json.gz")
    base_open = prepare(202, seed=1500, stock=4, reverse_priority=True)
    ports = switches(Settlement(base_open))
    settings = {v: grants(v, ports, "location") for v in (2, 11)}
    idmap = np.arange(base_open.sink + 1, dtype=np.int32)
    result = {}
    expected_routes = {}
    opening_route = None
    for prep in ("baseline", "relocated", "page", "guard"):
        opening = replace(
            base_open,
            mask=base_open.mask & np.uint8(7)
            if prep not in ("page", "guard")
            else np.zeros_like(base_open.mask),
        )
        graph, p = (opening, idmap) if prep == "baseline" else instrument(opening)
        root = Settlement(graph).advance()
        digest = sha256()
        for h in sorted(int(p[h]) for h in np.flatnonzero(root.a.active)):
            local = root.words(p[h]) & 7
            digest.update(h.to_bytes(8, "big"))
            digest.update(len(local).to_bytes(8, "big"))
            digest.update(local.tobytes())
        if opening_route is None:
            opening_route = digest.hexdigest()
        else:
            assert digest.hexdigest() == opening_route
        assert all(
            (int(root.debit[p[int(h)]]), int(root.credit[p[int(h)]]))
            == (s["debit"], s["credit"])
            for h, s in old["sites"].items()
        )
        for mode in sorted(archived):
            for setting, origins in settings.items():
                key = f"{mode}/{setting}"
                start = source(root, p, [p[h] for h in origins], mode)
                suffix = old["modes"]["location"]["runs"][str(setting)]["words"]
                changed = np.flatnonzero(
                    start.credit + start.debit != root.credit + root.debit
                )
                assert {str(p[h]) for h in changed} == set(suffix)
                for h, word in suffix.items():
                    actual = observations(start, root, p[int(h)])
                    assert [w % 8 for w in actual] == [
                        w % 8 for w in bytes.fromhex(word)
                    ]
                for h, word in archived[mode][setting].items():
                    actual = observations(start, root, p[int(h)])
                    mask = 255 if prep not in ("page", "guard") else 199
                    assert bytes(w & mask for w in actual) == bytes(
                        w & mask for w in bytes.fromhex(word)
                    )
                records = {}
                for extra in range(3):
                    gates, digest = echo(
                        start, p, extra, prep, meter=prep != "baseline"
                    )
                    if prep == "baseline":
                        expected_routes[key, extra] = digest
                    else:
                        assert digest == expected_routes[key, extra]
                    records[extra] = {
                        "dates": gates,
                        "allHomeRoute": digest,
                        "openingRoute": opening_route,
                    }
                result[f"{prep}/{key}"] = records
    return result


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--record", action="store_true")
    if not __debug__:
        cmd.error("Run with assertions enabled")
    raw = json.dumps(collect(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "stamps.json"
    if cmd.parse_args().record:
        dest.write_text(raw)
    else:
        assert dest.read_text() == raw
    print(
        "72 continuations: source control, clock readers, two-label query and guarded packet"
    )
