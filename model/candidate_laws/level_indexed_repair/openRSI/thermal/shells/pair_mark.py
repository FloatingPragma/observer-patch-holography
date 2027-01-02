"""Recover every delivered page from the payment matches. See PAIR_MARK.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "acquire_pair_mark.py"))
S = Q["S"]
ORIG = run_path(str(HERE / "original.py"))
DIGEST = "e7055c9691b30dc40aa1c5ceaf549b1bb41d9bee85607e9704119804827231dd"
A, B, M = S["A"], S["B"], S["M"]


def replay(state, rows, contacts):
    """Recover packets in causal order. A writer seals before copying."""
    books = S["L"]["unpack"](rows)
    signed = {u: [contacts[u][k % 8] for k in row] for u, row in books.items()}
    pred, order = ORIG["GRAPH"](signed)
    packets = {}
    seen = []
    paths = []
    for u, k in order:
        credit, mask, pages = state[u]
        mark = books[u][k - 1] >> 3
        v = signed[u][k - 1]
        if v < 0:
            assert mark == mask
            packets[u, k] = (credit, mask, pages)
            continue
        src = pred[u, k][-1]
        sent, bits, originals = packets.pop(src)
        assert src[0] == v and bits == mark
        joined = mask | bits
        keep = list(pages)
        credit += 1
        if joined != mask and joined in ORIG["PAIRS"]:
            idx = ORIG["PAIRS"].index(joined)
            assert not keep[idx]
            keep[idx] = (credit << 32) + u + 1
        current = tuple(x or y for x, y in zip(keep, originals, strict=True))
        state[u] = (credit, joined, current)
        if u == A:
            seen.append(([credit, v, list(originals)], bits, current))
        if u in (3253, M, A) and joined != mask and joined & 16:
            paths.append((v, sent, u, credit))
    assert not packets
    return seen, paths


def claim(payer, rev):
    # Slot 1 is pair 5. Slot 2 is pair 9.
    x = {B: 3070, M: 3253, A: 3072}[payer]
    common = (8 << 32) + 1446 if rev else (12 << 32) + 1569
    return [0, (1 << 32) + x + 1, common] + [0] * 7


def identify(seen, word):
    """Hide the payer names, retain only the label bit and the first intake."""
    size = next(i for i, k in enumerate(word[2:]) if k % 8 < 3)
    assert size in (1, 2)
    group = [bits & 16 for _, bits, _ in seen[1 : size + 1]]
    return "pair" if size == 2 else "main" if group[0] else "reference"


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "PAIR_MARK_PLAN.md").read_bytes()).hexdigest() == Q["PLAN"]
    raw = decompress(Q["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, _, _, _, _, saved = Q["R"]["A"]["load"]()
    old = Q["Z"]["baseline"]()
    sec = S["evidence"]()
    archive = json.loads(raw)
    assert len(archive) == 4
    for trial, (rev, mute, sites, low, pre, series) in enumerate(archive):
        assert (rev, mute) == (bool(trial // 2), bool(trial % 2))
        assert sites == [1830, 4160, 2420, 1322, 572]
        assert saved[rev][0] == old[rev][0] == sec[rev][0] == rev
        earlier, donors, held = old[rev][1]
        records = {(h, j): (c, b) for h, j, c, b in sec[rev][1]}
        panel = Q["Z"]["panel"](earlier, donors, held)
        plain = ORIG["plain"]
        assert plain(low) == {
            u: w
            for u, w in Q["R"]["A"]["words"](saved[rev][1], "low", False).items()
            if w
        }
        labels = dict(zip(sites, [1, 2, 4, 8, 0 if mute else 16], strict=True))
        contacts = {
            u: [-v for v in row] + sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        base = {u: (0, labels.get(u, 0), (0,) * 10) for u in links}
        replay(base, low, contacts)
        for rows, older in zip(pre, earlier, strict=True):
            assert plain(rows) == plain(older)
            replay(base, rows, contacts)
        counts = Counter()
        for (h, step, runs), (donor, prior, _) in zip(series, panel, strict=True):
            assert h == donor and plain(step) == plain(prior)
            state = base.copy()
            _, stamp = replay(state, step, contacts)
            assert [j for j, *_ in runs] == [0, 8]
            for j, cuts, posts, incoming, retained in runs:
                c, b = records[h, j]
                assert cuts == c and plain(posts) == plain(b)
                seen, trail = replay(state.copy(), posts, contacts)
                assert [x[0] for x in seen[: len(incoming)]] == incoming
                assert [x[0] for x in incoming] == ([18, 19, 20] if j else [18, 19])
                assert retained == list(seen[len(incoming) - 1][2]) == claim(A, rev)
                for (i, payer, pages), bits, kept in seen[: len(incoming)]:
                    assert pages == claim(payer, rev) and list(kept) == retained
                    assert bits == (29 if payer == M and not mute else 13)
                if mute:
                    assert not (stamp + trail)
                else:
                    source_steps = [v for v in stamp + trail if v[2] == 3253]
                    front = [v for v in trail if v[2] in (M, A)]
                    assert len(source_steps) == 1
                    where = next(i for i, p, _ in incoming if p == M)
                    assert front == [(3253, 24, M, 17), (M, 17, A, where)], front
                if j:
                    word = S["L"]["unpack"](posts)[A]
                    result = identify(seen, word)
                    # Compare only after computing the payload answer.
                    first = S["answer"]([-contacts[A][w % 8] for w in word])
                    if not mute:
                        assert result == (
                            "pair"
                            if len(first) == 2
                            else "main"
                            if first == (M,)
                            else "reference"
                        )
                    if h is not None:
                        counts[result] += 1
        assert counts == (
            {"reference": 132, "pair": 3}
            if mute
            else {"main": 90, "pair": 3, "reference": 42}
        )
        print(rev, mute, len(series), counts)


if __name__ == "__main__":
    check()
