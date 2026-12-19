"""Independent check starting at every B offer and reading the digit words backwards."""

import json
import numpy as np
import pytest
from . import example, packet, read


def reverse(words, table):
    code = words.transpose(1, 0, 2).reshape(1280, -1)
    lab = table.transpose(1, 0, 2).reshape(1280, -1)

    def pos(home, peer, index):
        start = index // 3 * 3
        return start + int(np.flatnonzero(lab[home, start : start + 3] == peer)[0])

    trials = {}
    # Base-three words for (own in, peer in, own out, peer out).
    for q, stay, take, move in ((-1, 10, 28, 12), (1, 70, 52, 68)):
        for b, k in np.argwhere((code == stay) | (code == move)).tolist():
            s = k // 3 + 1
            if s < 25:
                continue
            m = int(lab[b, k])
            r0 = k - 1
            while r0 >= 0 and code[b, r0] == stay:
                r0 -= 1
            if r0 < 0 or code[b, r0] != take or lab[b, r0] != m or r0 // 3 != s - 3:
                continue
            i = pos(m, b, r0) - 1
            while i >= 0 and code[m, i] == stay:
                i -= 1
            if (
                i < 0
                or code[m, i] != take
                or r0 // 3 - i // 3 not in (0, 1)
                or i // 3 < 22
            ):
                continue
            a = int(lab[m, i])
            p = pos(a, m, i)
            if (
                a == b
                or b in table[0, a]
                or not (code[a, i // 3 * 3 : p] == stay).all()
            ):
                continue
            assert code[a, p] == move
            sent = code[b, k] == move
            j = pos(m, b, k)
            dest = pos(m, a, k)
            if dest < j:
                dest = None if s == len(words) else pos(m, a, k + 3)
            params = (i // 3, a, m, b, q, r0 // 3 + 1, s, bool(sent))
            assert params not in trials
            if dest is None:
                trials[params] = None
                continue
            traced = sent and (code[m, j + 1 : dest] == stay).all()
            # Read what M showed from M's own copy. A sees its mirror.
            seen = int(code[m, dest]) // 27 - 1
            received = code[m, dest] == move
            trials[params] = (dest // 3 + 1, seen, bool(received), bool(traced))
    return trials


@pytest.mark.parametrize("key", packet.keys())
def test_reverse_and_score(key):
    expected = json.loads((packet.HERE / "results.json").read_bytes())
    assert expected["packets"] == packet.archive.digest(packet.VIEW / "hashes.json")
    rows, result = read.starts(key)
    assert result == expected["starts"][key]
    data = packet.read(key)
    observed = {
        (r["t"], r["a"], r["m"], r["b"], r["q"], r["r"], r["s"], r["send"]): (
            r["u"],
            r["shown"],
            r["take"],
            r["link"],
        )
        if "u" in r
        else None
        for r in rows
        if "send" in r
    }
    assert len(observed) == result["all"]["eligible"]
    assert observed == reverse(*data[:2])
    assert len(rows) == int(np.sum(data[0][21:-1, :, -1] // 3 % 3 != 1))
    assert sum(result["all"]["results"].values()) == len(rows)
    assert result["sensitivity"]["score"] > 100
    selected = [r for r in rows if r.get("chosen") and "send" in r]
    assert {r["send"] for r in selected} == {True, False}
    # Readout control, no new settlement. One flipped display kills this score.
    selected[0] = dict(
        selected[0], shown=0 if selected[0]["send"] else selected[0]["q"]
    )
    assert read.sensitivity(selected)["score"] == 0


def test_home_zero():
    ref = json.loads((packet.HERE / "example.json").read_bytes())
    assert ref["manifest"] == packet.pins()["manifest"]
    for key in packet.keys():
        assert ref["all_zero_attempts"][key] == [
            r for r in read.starts(key)[0] if r["a"] == 0
        ]
    (row,) = [r for r in ref["all_zero_attempts"][example.KEY] if "u" in r]
    assert [row[k] for k in ("m", "b", "d", "r", "s", "u")] == [64, 67, 37, 38, 40, 41]
    assert row["link"] and not row["take"]
    assert example.trace(*packet.read(example.KEY)[:2], row) == ref["trace"]
    assert [s["receiver"] for s in ref["seals"]] == [0, 64, 67, 1279]
    assert len({s["active_sha256"] for s in ref["seals"]}) == 1
