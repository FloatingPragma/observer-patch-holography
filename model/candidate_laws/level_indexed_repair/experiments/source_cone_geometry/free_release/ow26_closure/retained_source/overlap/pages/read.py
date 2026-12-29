"""Replay page authorship, first-copy delivery, observer clocks and the blind controls."""

from collections import Counter, defaultdict, deque
import gzip
import json
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = (3, 12)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


class Reader:
    def __init__(self, marks, roster):
        self.labels = defaultdict(int, {int(k): v for k, v in marks.items()})
        self.roster = roster
        self.pages = defaultdict(dict)
        self.credit = Counter()
        self.history = defaultdict(list)

    def snapshot(self, home):
        return [self.credit[home], [self.pages[home].get(pair) for pair in PAIRS]]

    def follow(self, words):
        # Replay the local order and the two ends of every directed payment.
        # An issue carries the pages that had actually arrived when it was made.
        backlog = {int(k): deque(bytes.fromhex(v)) for k, v in words.items()}
        pending = defaultdict(deque)
        remaining = sum(map(len, backlog.values()))
        while remaining:
            progress = 0
            for h, book in backlog.items():
                while book:
                    mask, op = divmod(book[0], 8)
                    row = self.roster[str(h)]
                    if op < 3:
                        assert mask == self.labels[h]
                        v = row["doors"][op]
                        if v is not None:
                            pending[h, v].append((mask, self.pages[h].copy()))
                    else:
                        assert op < 6
                        v = row["incoming"][op - 3]
                        if not pending[v, h]:
                            break
                        incoming, carried = pending[v, h].popleft()
                        assert incoming == mask
                        self.credit[h] += 1
                        combined = self.labels[h] | mask
                        if combined != self.labels[h] and combined in PAIRS:
                            assert combined not in self.pages[h]
                            self.pages[h][combined] = [h, self.credit[h]]
                        self.labels[h] = combined
                        for pair, page in carried.items():
                            self.pages[h].setdefault(pair, page)
                        self.history[h].append((v, self.snapshot(h)))
                    book.popleft()
                    progress += 1
            assert progress, "Unmatched reciprocal receipt or local-order cycle"
            remaining -= progress
        assert not any(pending.values()), "Unmatched working issue"


def opcodes(words):
    return {k: bytes(v % 8 for v in bytes.fromhex(raw)) for k, raw in words.items()}


def compare_books(reference, frames):
    fresh = [opcodes(frame) for frame in frames]
    if reference:
        assert fresh == reference
    return fresh


def infer(panel, held, src, aperture):
    reference, travel = [], []
    mid = panel["path"][len(panel["path"]) // 2]
    inside = set(aperture["interior"])
    authors = panel["writers"]
    other = [src["groups"][0][2], src["groups"][1][1]]
    assert not set(panel["path"]).intersection(inside)
    settings = {**panel["settings"], "guard": held["guard"]}
    results = {}
    for mode, setting in settings.items():
        results[mode] = {}
        for arm, row in setting["arms"].items():
            reader = Reader(setting["marks"], panel["roster"])
            for phase in ("pre", "probe"):
                reader.follow(src["cases"][arm][phase])
            assert not any(reader.pages.values())
            frames = [row["call"]] + [s["words"] for s in row["stages"]]
            reference = compare_books(reference, frames)
            reader.follow(frames[0])
            for home, state in row["local"].items():
                assert reader.snapshot(int(home)) == state
            local = []
            for j, caller in enumerate(panel["callers"]):
                credit, copies = reader.snapshot(caller)
                assert credit == 1 and reader.history[caller][0][0] == authors[j]
                expect = (
                    None if mode == "blind" and j else [authors[j], 2 + int(arm[j])]
                )
                assert copies[j] == expect
                local.append(copies[j])
            for i, stage in enumerate(row["stages"]):
                reader.follow(stage["words"])
                assert reader.snapshot(mid) == stage["receiver"]
                if i == 8:
                    assert reader.credit[mid] == 1
                    sender, (stamp, pages) = reader.history[mid][0]
                    assert stamp == 1
                    if mode == "guard":
                        assert pages == [[h, 1] for h in src["hubs"]]
                    else:
                        assert pages == [
                            [other[0], 1 + int(arm[0])],
                            None if mode == "blind" else [other[1], 1 + int(arm[1])],
                        ]
                    results[mode][arm] = (local, pages, sender)
            if mode == "blind":
                continue
            shots = held["flights" if mode == "both" else "guard_shots"][arm]
            assert reader.snapshot(mid)[1] == shots["initial"] == shots["final"]
            for costs in shots["prices"].values():
                assert set(map(int, costs)) == {
                    h for group in src["groups"] for h in group
                }
                for home, (debit, peer, peer_book) in costs.items():
                    receipt = bytes.fromhex(peer_book)[0]
                    assert debit % 8 < 3 and 3 <= receipt % 8 < 6
                    assert debit >> 3 == receipt >> 3
                    assert held["roster"][home]["doors"][debit % 8] == peer
                    assert held["roster"][str(peer)]["incoming"][
                        receipt % 8 - 3
                    ] == int(home)
            travel = compare_books(travel, [words for _, words in shots["shots"]])
            assert len(travel) == 24
            for n, words in shots["shots"]:
                assert n == sum(
                    w % 8 >= 3 for w in bytes.fromhex(words.get(str(mid), ""))
                )
            cut = shots["vacancy"]
            n, words = shots["shots"][cut["admission"] - 1]
            assert n > 0 and not set(map(int, words)).intersection(inside)
            target = cut["target"]
            assert set(cut["words"]) == {str(mid), str(target)} and cut["loss"] == 0
            debit, receipt = (
                bytes.fromhex(cut["words"][str(h)]) for h in (mid, target)
            )
            assert len(debit) == len(receipt) == 1 and debit[0] >> 3 == receipt[0] >> 3
            assert panel["roster"][str(mid)]["doors"][debit[0] % 8] == target
            assert panel["roster"][str(target)]["incoming"][receipt[0] % 8 - 3] == mid
            assert bytes.fromhex(words[str(mid)])[0] == debit[0]
    return results


def entropy(keys):
    weights = Counter(keys)
    return -sum((n / len(keys)) * log(n / len(keys)) for n in weights.values())


def study(groups, result):
    for k, block in enumerate(groups):
        q = k / 4
        ideal = log(2) + sum(-x * log(x) for x in (q, 1 - q) if x)
        for mode, rows in result.items():
            direct, far, union = [], [], []
            for label in block:
                local, joint, _ = rows[label]
                direct.append(str(local))
                far.append(str(joint))
                union.append(str((local, joint)))
            if mode == "both":
                assert abs(entropy(direct) - ideal) < 1e-12
                assert abs(entropy(far) - ideal) < 1e-12
                assert entropy(union) == entropy(far)
            elif mode == "guard":
                assert abs(entropy(direct) - ideal) < 1e-12
                assert entropy(far) == 0 and entropy(union) == entropy(direct)
            else:
                assert abs(entropy(far) - log(2)) < 1e-12
    return next(iter(result["both"].values()))[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panels = load(HERE / "books.json.gz")
    controls = load(HERE / "held.json.gz")
    src = load(HERE.parent / "books.json.gz")["2"]
    aperture = load(HERE.parent / "aperture/books.json.gz")["2"]
    for width, panel in panels.items():
        observations = infer(panel, controls[width], src, aperture)
        sender = study(src["blocks"], observations)
        shots = controls[width]["flights"]["11"]["shots"]
        print(
            f"Collar {width}: exterior first payer ends {str(sender)[-6:]}; "
            f"{sum(n > 0 for n, _ in shots)} of 24 releases return, "
            f"{sum(n for n, _ in shots)} receiver receipts."
        )
    print(
        "Four profiles from the first distant receipt; two with one caller blind;"
        " one when two source writers are guarded. All compact routes coincide."
    )
