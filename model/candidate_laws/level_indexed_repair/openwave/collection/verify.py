"""Count collection events from gated native detector and neighbour books."""
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
PORTS = tuple(range(32,38))


def scoring_menu(file):
    with np.load(file, allow_pickle=False) as z:
        menu = z["menu"].tolist()
    arms = [m for n in menu for m in (n, 63 ^ n)] + [1 << i for i in range(6)]
    return arms + [None] + arms


@dataclass
class Page:
    home: int
    near: tuple
    priority: tuple
    words: np.ndarray
    cuts: np.ndarray

    def tickets(self, window, code):
        lo, hi = self.cuts[window : window + 2]
        operations = self.words & 7
        before = int(np.count_nonzero(operations[:lo] == code))
        result = []
        for n, j in enumerate(np.flatnonzero(operations[lo:hi] == code), 1):
            pos = int(lo + j)
            result.append(
                (
                    before + n,
                    int(self.words[pos] >> 3),
                    pos + 1,
                    int(np.count_nonzero(operations[: pos + 1] >= 3)),
                )
            )
        return result


def copy_page(z, u):
    lo, hi = z["start"][u : u + 2]
    return Page(
        u,
        tuple(z["near"][u]),
        tuple(z["priority"][u]),
        z["tape"][lo:hi].copy(),
        z["cuts"][:, u].copy(),
    )


def acquire_visible(z, hidden):
    # The two witness neighbours discover enrollment at their own doors.
    neighbours = tuple(u for u in range(38) if u != hidden and hidden in z["near"][u])
    assert len(neighbours) == 2
    return neighbours, {
        u: copy_page(z, u) for u in sorted(set(neighbours) | (set(PORTS) - {hidden}))
    }


def decode(hidden, neighbours, pages, sink):
    assert hidden not in pages
    nw = len(next(iter(pages.values())).cuts) - 1
    calls = []
    for window in range(nw):
        visible = []
        for u in PORTS:
            if u == hidden:
                continue
            p = pages[u]
            visible.extend((u, t) for t in p.tickets(window, p.near.index(sink)))
        influx = {}
        for u in neighbours:
            p = pages[u]
            sent = p.tickets(window, p.near.index(hidden))
            heard = p.tickets(window, 3 + p.priority.index(hidden))
            influx[u] = (sent, heard)
        net = sum(len(sent) - len(heard) for sent, heard in influx.values())
        calls.append(
            dict(visible=visible, neighbours=influx, net=net, total=len(visible) + net)
        )
    return calls


def check(path):
    with np.load(path, allow_pickle=False) as z:
        calls = {}
        for h in PORTS:
            neighbours, pages = acquire_visible(z, h)
            calls[h] = decode(h, neighbours, pages, 40)

    # The funding register and the covered station are only available below.
    scoring = scoring_menu(path)
    masks = []
    with np.load(path, allow_pickle=False) as z:
        for h, reports in calls.items():
            p = copy_page(z, h)
            totals = [Counter(), Counter()]
            marked = defaultdict(dict)
            truths = Counter()
            data = []
            for k, (mask, call) in enumerate(zip(scoring, reports, strict=True)):
                if mask is None:
                    continue
                funded = (mask >> (h - 32)) & 1
                actual_h = p.tickets(k, p.near.index(40))
                actual = len(actual_h) + len(call["visible"])
                assert len(actual_h) <= 1 and actual == mask.bit_count()
                assert call["net"] + funded == len(actual_h)
                assert call["total"] == actual - funded
                totals[funded][actual] += 1
                neighbours = []
                for u, (sent, heard) in call["neighbours"].items():
                    at_h = p.tickets(k, 3 + p.priority.index(u))
                    from_h = p.tickets(k, p.near.index(u))
                    # Absolute link ordinals and payloads match in each direction.
                    assert [t[:2] for t in sent] == [t[:2] for t in at_h]
                    assert [t[:2] for t in heard] == [t[:2] for t in from_h]
                    neighbours.append([u, len(sent), len(heard)])
                visible = [u for u, t in call["visible"]]
                net = call["net"]
                possibilities = [
                    (grant, new)
                    for grant in (0, 1)
                    for new in (0, 1)
                    if new - grant == net
                ]
                assert (funded, len(actual_h)) in possibilities
                if len(possibilities) == 1:
                    truths["coverageSelectsGrantAndExit"] += 1
                else:
                    truths["netZero"] += 1
                witness = dict(
                    window=k,
                    visible=visible,
                    neighbours=neighbours,
                    net=net,
                    noGrantPrediction=call["total"],
                    sealedTotal=actual,
                    directGrant=funded,
                )
                if funded == 0 and actual in (2, 3):
                    marked[tuple(visible)].setdefault(actual, witness)
                data.append(witness)
            pair = next(
                ([v[2], v[3]] for v in marked.values() if {2, 3} <= v.keys()), None
            )
            masks.append(
                dict(
                    hidden=h,
                    noHiddenGrant=totals[0],
                    hiddenGrant=totals[1],
                    actualTwoThreeSameVisible=pair,
                    binaryCap=truths,
                    windows=data,
                )
            )
    return dict(
        name=path.name, sha256=sha256(path.read_bytes()).hexdigest(), masks=masks
    )



if __name__ == "__main__":
    eligible, missed, resolved = 0, 0, 0
    for source in sorted(HERE.glob("phase-*-books.npz")):
        checked = check(source)
        for m in checked["masks"]:
            eligible += sum(m["noHiddenGrant"].values())
            missed += sum(m["hiddenGrant"].values())
            resolved += m["binaryCap"]["coverageSelectsGrantAndExit"]
    assert (eligible,missed,resolved) == (720,624,244)
    witness = json.loads((HERE / "unknown-grant.json").read_bytes())
    assert list(map(len, witness["terminalOriginals"])) == witness["trueCounts"] == [2,3]
    assert len(witness["identicalWorkingBooks"]) == 37 and witness["workingContacts"] == 36
    assert witness["addedTerminalOriginal"] == dict(issuer=35, side=1, entry=112, credit=54)
    print("720 masked counts, 624 concealed-grant controls, 244 uniquely resolved grant/exit pairs")
