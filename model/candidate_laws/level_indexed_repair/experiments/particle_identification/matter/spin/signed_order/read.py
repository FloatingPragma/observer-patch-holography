"""Score local order readings from bilateral paid records, including their controls."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[2] / "joint/rest_transfer/order_page"
score = runpy.run_path(str(OLD / "score.py"))


def book(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def replay(frames, roster, masks):
    history, pages = defaultdict(list), defaultdict(dict)
    credit = Counter()
    for frame in frames:
        offered = {}
        received = []
        for key, blob in frame.items():
            site = int(key)
            doors, payers = roster[key]
            for word in bytes.fromhex(blob):
                op, tags = word % 8, word >> 3
                history[site].append(word)
                if op < 3:
                    assert tags == masks[site]
                    assert (site, doors[op]) not in offered
                    offered[site, doors[op]] = (tags, pages[site].copy())
                else:
                    assert op < 6
                    received.append((payers[op - 3], site, tags))
        assert {a for a, _ in offered}.isdisjoint(b for _, b, _ in received)
        for sender, site, tags in received:
            carried, originals = offered.pop((sender, site))
            assert carried == tags
            credit[site] += 1
            joined = masks[site] | tags
            if joined != masks[site] and joined.bit_count() == 2:
                assert str(joined) not in pages[site]
                pages[site][str(joined)] = [site, credit[site]]
            masks[site] = joined
            for slot, page in originals.items():
                pages[site].setdefault(slot, page)
        assert not offered
    return history, pages, masks


def main():
    data = book(HERE / "books.json.gz")
    old = book(OLD / "books.json.gz")
    plain = book(OLD.parent / "books.json.gz")
    weights, rotors = score["calibrate"](book(score["CHARGE"] / "books.json.gz"))
    assert data["guides"] == old["guides"] == plain["guides"]
    assert len(data["cases"]) == 192
    signs = Counter()
    for i, g in enumerate(data["guides"]):
        s, u, t, b, w, z, _, r, y, end = g
        signs[weights[s]] += 1
        for priority, roster in enumerate(data["rosters"]):
            (x,) = set(roster[str(u)][0]) - {s, t}
            snapshots = {}
            for rest in (0, 1):
                for order in ("SX", "XS"):
                    reference = plain["cases"][f"{i}/{priority}/{rest}/both"]
                    src = old["cases"][f"{i}/{priority}/{rest}/both/{order}/live"]
                    snapshots[rest, order] = score["reading"](
                        src,
                        reference,
                        plain["rosters"][priority],
                        g,
                        "live",
                        weights,
                        rotors,
                    )["U"]
                    cut = src["stops"]["T"]["frame"]
                    slot = "3" if rest and order == "SX" else "5"
                    assert src["stops"]["T"]["pages"] == {slot: [u, 1]}
                    for setting in ("none", "3", "5", "both"):
                        key = f"{i}/{priority}/{rest}/{order}/{setting}"
                        case = data["cases"][key]
                        masks = defaultdict(
                            int,
                            {
                                u: 1,
                                s: 2,
                                x: 4,
                                t: 8,
                                b: 8,
                                w: 2,
                                y: 4,
                                end: int(setting in ("3", "both")),
                                r: int(setting in ("5", "both")),
                            },
                        )
                        expected = ((end, w), (r, y), (w, b), (y, b), (t, b), (t, z))
                        for frame, (payer, receiver) in zip(
                            case["frames"], expected, strict=True
                        ):
                            assert set(frame) == {str(payer), str(receiver)}
                            (op,) = bytes.fromhex(frame[str(payer)])
                            assert (
                                op % 8 < 3 and roster[str(payer)][0][op % 8] == receiver
                            )
                        history, pages, masks = replay(
                            src["frames"][:cut] + case["frames"], roster, masks
                        )
                        for site, label, credit in ((b, "atB", 3), (z, "atZ", 1)):
                            reading = case[label]
                            assert reading["mask"] == masks[site] == 15
                            assert reading["credit"] == credit and reading["debit"] == 0
                            assert reading["stock"] == 1 + credit
                            assert reading["words"] == bytes(history[site]).hex()
                            assert reading["pages"] == pages[site]
                        assert pages[z] == {slot: [u, 1]}
                        # With mark 8 at B, an unpaired 2 on B's first
                        # calibration intake also authors the local 10 page.
                        desired = {"10": [b, 1]} if setting in ("none", "5") else {}
                        if setting in ("3", "both"):
                            desired["3"] = [w, 1]
                        if setting in ("5", "both"):
                            desired["5"] = [y, 1]
                        desired.setdefault(slot, [u, 1])
                        assert pages[b] == desired

            for order in ("SX", "XS"):
                full, empty = snapshots[1, order], snapshots[0, order]
                assert {
                    v: full[0][v] - empty[0][v]
                    for v in full[0]
                    if full[0][v] != empty[0][v]
                } == {u: 1}
                assert {
                    v: (full[2][v] - empty[2][v]) % 3
                    for v in full[2]
                    if full[2][v] != empty[2][v]
                } == {u: weights[s]}
            assert snapshots[1, "SX"] == snapshots[1, "XS"]
            for setting in ("none", "3", "5", "both"):
                a, b_ = [
                    data["cases"][f"{i}/{priority}/1/{o}/{setting}"]
                    for o in ("SX", "XS")
                ]
                assert a["frames"] == b_["frames"]
                assert (a["atB"] == b_["atB"]) == (setting == "both")
                assert a["atZ"]["words"] == b_["atZ"]["words"]
                assert a["atZ"]["pages"] != b_["atZ"]["pages"]
    assert signs == {1: 3, 2: 3}
    print(
        "192 continuations verified: B loses order on 12/48 occupied comparisons; Z distinguishes all 48."
    )


if __name__ == "__main__":
    main()
