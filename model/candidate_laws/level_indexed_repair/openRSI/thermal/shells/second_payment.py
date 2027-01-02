"""Two arrivals at 3251. See SECOND_PAYMENT.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE / "acquire_second_payment.py"))
L, R, X = Z["L"], Z["R"], Z["X"]
DIGEST = "f77fe724b5efff7c627dea58638a6be8d3246bf646154355e1b6d137ac19d2db"
A, B, M = 3251, 3432, 3434
START = {B: 11, 3249: 11, 3070: 18, 2899: 27, 2730: 37, 2897: 16}


def evidence():
    raw = decompress(Z["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def reference(j):
    """The branch from the second issue at B up to its delivery at A."""
    out = [B, 3249]
    if j >= 8:
        out.append(3070)
    if j >= 10:
        out.append(2899)
    if j == 12:
        out.extend([2730, 2899])
    if j >= 10:
        out.append(3070)
    if j >= 8:
        out.append(3249)
    if j >= 6:
        out.extend([3428, 3249])
    out.extend([B, 3621, B, A])
    assert len(out) == j + 2
    return out


def contacts(books, links, slots):
    return {
        u: [links[u][k % 8] if k % 8 < 3 else -slots[u][k % 8 - 3] for k in w]
        for u, w in books.items()
    }


def answer(word):
    assert word[:2] == [-B, M]
    end = next(i for i, w in enumerate(word) if i >= 2 and w > 0)
    assert word[end] == 3072
    return tuple(-v for v in word[2:end])


def check_start(row, cuts, case, head):
    # The trigger is a local receipt, with the cut read in that book.
    assert [(u, n) for u, k, n in cuts] == [(u, n) for u, v, n in Z["CASES"][case]]
    for (u, k, n), (_, v, _) in zip(cuts, Z["CASES"][case], strict=True):
        assert row[u].index(-v) + 1 == k
        assert (
            sum(t % 8 >= 3 for t in head[u]) + sum(x < 0 for x in row[u][:k])
            == START[u]
        )
    if case >= 4:
        assert sum(n for _, _, n in cuts) == 3


def branch(row, j):
    # Check from the first receipt through each station's last issue on
    # the reference. Other doors paid at the same opportunity are included.
    need = {B: [-3249, A, 3249, -3249, 3621, -3621, A], 3621: [-B, B]}
    r = [-3070, B, -B, 3070]
    if j >= 8:
        r.append(-3070)
    if j >= 6:
        need[3428] = [-3249, 3249]
    r.append(3428)
    if j >= 6:
        r.append(-3428)
    need[3249] = r + [B]
    if j >= 8:
        t = [-2897, 3249, -3249, 2899, 2897]
        if j >= 10:
            t.append(-2899)
        need[3070] = t + [3249]
    if j >= 10:
        need[2899] = [-3070, 2730] + ([-2730] if j == 12 else []) + [3070]
    if j == 12:
        need[2730] = [-2899, 2567, 2899]
    for u, part in need.items():
        assert row[u][: len(part)] == part
    assert set(need) == set(reference(j)[:-1])
    return need


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, links, hand, _, loads, _, saved = R["A"]["load"]()
    for (rev, trials), (key, (pre, donors, held)), (flag, records) in zip(
        saved, Z["baseline"](), evidence(), strict=True
    ):
        assert rev == key == flag
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        init = L["CHECK"]["A"]["start"](links, hand, loads, trials, "low", False)
        advance, _, _ = X["readers"](links, slots, loads, init, rev)
        common = advance(init, R["common"](), pre)
        low = R["A"]["words"](trials, "low", False)
        prefix = {
            u: low.get(u, b"") + b"".join(x.get(u, b"") for x in map(L["unpack"], pre))
            for u in set(START) | set(reference(12)) | {M}
        }
        assert sum(w % 8 >= 3 for w in prefix[A]) == 17
        panel = Z["panel"](pre, donors, held)
        items = iter(records)
        census = Counter()
        same = {}
        for h, step, untreated in panel:
            state = common if h is None else advance(common, [[h]], [step])
            assert set(prefix).isdisjoint(L["unpack"](step))
            p = L["CHECK"]["A"]["path"](links, *state, 2893)
            assert p[:7] == [2893, 3066, 2897, 3070, 3249, B, A]
            gap = p.index(A, 7) - 6
            assert gap in (4, 8, 10)
            if h is None:
                assert gap == 10
            inside = p[7 : 6 + gap]
            ordinary = L["unpack"](untreated)
            for j in Z["CASES"]:
                donor, setting, cuts, posts = next(items)
                assert (donor, setting) == (h, j)
                grants = [2893] + [u for u, k, n in cuts for _ in range(n)]
                L["CHECK"]["block"](
                    links, rev, state[0].copy(), state[1].copy(), grants, posts
                )
                books = L["unpack"](posts)
                row = contacts(books, links, slots)
                check_start(row, cuts, j, prefix)
                obs = answer(row[A])
                if h is not None:
                    census[j, obs] += 1
                if j <= 1:
                    assert obs == (M,)
                    if j == 0:
                        assert posts == untreated
                    if j == -1:
                        assert row[A][:5] == [-B, M, -M, 3072, -B]
                    continue
                r = branch(row, j)
                assert set(inside).isdisjoint(r)
                for u, part in r.items():
                    word = prefix[u] + books[u][: len(part)]
                    assert same.setdefault((j, u), word) == word
                assert books[A][:2] == ordinary[A][:2]
                assert [v for v in row[A][:5] if v < 0].count(-B) == 2
                assert -M in row[A][:5]
                # Original interior entries through payment back to A.
                for u, n in Counter(inside).items():
                    if (j, gap, u) == (4, 10, 2901):
                        # The first reply has already made A pay 3072.
                        assert row[3072][:2] == [-A, 2901]
                        together = sorted((3072, 3074), reverse=rev)
                        assert row[2901][:4] == [-v for v in together] + [3074, 2732]
                        assert len(ordinary[2901]) >= 2 and n == 1
                    else:
                        assert books[u][: 2 * n] == ordinary[u][: 2 * n]
                pair = tuple(sorted((M, B), reverse=rev))
                assert obs == ((M,) if gap < j else (B,) if gap > j else pair)
            # Every B book through its second payment to A is the same.
            assert len({v for (j, u), v in same.items() if u == B}) == 1
        assert next(items, None) is None
        assert (census[8, (M,)], census[8, pair], census[8, (B,)]) == (90, 3, 42)
        print(
            "Priority reversed",
            rev,
            len(records),
            "trials. At 8, main 90, pair 3, reference 42.",
        )


if __name__ == "__main__":
    check()
