"""Cross-check Hinge Votes with full journals, signed clocks and withheld last pages."""

from collections import Counter
from hashlib import sha256
import json

import networkx as nx
import numpy as np
from flint import fmpq as Q

from ..hinge import law
from ..hinge.screen import Screen
from . import journal, kernel, native_hand as hand
from .anticipate import Reader, reference, last_wave, opposite


def require(condition):
    if not condition:
        raise ValueError("Receiver control failed")


def audit(s, books, frozen, op):
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    metadata = dict(nx.all_pairs_shortest_path_length(graph))
    steps = max(map(len, books))
    wave, digest, error = kernel.release(s, op, steps, bits=journal.BITS)
    require(error < Q(1, 2**80))
    totals = Counter(early=0)
    hash_pages = sha256()
    base = reference(s)
    phases = hand.table(s.n_homes)
    require(len(set(phases.values())) == len(phases))
    replays = {}
    for h, book in enumerate(books):
        distances = metadata[h]
        require(len(book) == len(frozen[h]) == max(distances.values()) + 1)
        reader = Reader(s, base, h)
        for t, page in enumerate(book):
            other = frozen[h][t]
            require(page.arrivals == other.arrivals and page.wave == other.wave)
            require(
                all(
                    x * journal.UNIT == y
                    for x, y in zip(wave[t, h].flat, page.wave, strict=True)
                )
            )
            if t:
                # The next page is excluded from all prediction inputs.
                predicted = reader.predict()
                last = None not in predicted.values()
                require(last == (t == len(book) - 1))
                if last:
                    expected = reader.next_hand(book[t - 1].dial, predicted)
                    prior = reader.origins | predicted
                    # Reuse only predictions with the identical complete inferred input.
                    key = (t, tuple(prior[j] for j in range(s.n_homes)))
                    if key not in replays:
                        replays[key] = last_wave(s, key[1], t)
                    require(replays[key][h] == page.wave)
                    totals["last_wave_words"] += len(page.wave)
                    require(expected == page.dial)
                    totals["last_hand"] += 1
                require(predicted.keys() == {g for _, g, _ in page.arrivals})
                for k, g, words in page.arrivals:
                    require(
                        k
                        == next(
                            i
                            for i, j in enumerate(s.across[h])
                            if metadata[j][g] == t - 1
                        )
                    )
                    if predicted[g] is None:
                        totals["unresolved"] += 1
                    else:
                        require(predicted[g] == words)
                        totals["early" if not last else "last"] += 1
            for _, g, words in page.arrivals:
                require(distances[g] == t and words == books[g][0].arrivals[0][2])
            old = reader.charge
            reader.append(page.arrivals)
            signed = reader.charge
            require(page.dial == phases[t + signed] and other.dial == phases[signed])
            if t:
                totals["pages"] += 1
                require(hand.clock_readings(s.n_homes, page.dial, signed) == [t])
                require(hand.clock_readings(s.n_homes, other.dial, signed) == [0])
                totals["unadjusted_miss"] += int(
                    hand.clock_readings(s.n_homes, page.dial, 0) != [t]
                )
                totals["sign_control_miss"] += int(
                    hand.clock_readings(s.n_homes, page.dial, -signed) != [t]
                )
                totals["stalls"] += int(signed - old == -1)
                totals["reversals"] += int(signed - old < -1)
            hash_pages.update(
                (str((h, t, page.arrivals, page.dial, page.wave)) + "\n").encode()
            )
        require(len(reader.origins) == s.n_homes)
    return dict(
        counts=dict(sorted(totals.items())),
        wave_sha256=digest,
        pages_sha256=hash_pages.hexdigest(),
        terminal_zero=list(books[0][-1].dial),
        versions=[[k - 1, n] for k, n in sorted(Counter(map(len, books)).items())],
    )


def twin(s, op, books):
    # At home zero withhold the last two shells and flip one most distant home.
    h = books[0][-1].arrivals[0][1]
    alternative = opposite(s, op, h)
    other = journal.settle(s, alternative)
    a, b = books[0], other[0]
    require(a[:-2] == b[:-2])

    def signs(page):
        return {g: journal.tag(words) for _, g, words in page.arrivals}

    x, y = signs(a[-2]), signs(b[-2])
    differences = sorted(g for g in x if x[g] != y[g])
    reader = Reader(s, reference(s), 0)
    for page in a[:-2]:
        reader.append(page.arrivals)
    forecast = reader.predict()
    require(differences and all(forecast[g] is None for g in differences))
    return dict(switched=h, unchanged_through=len(a) - 3, next_opposite=differences)


def trial(level):
    s = Screen(level)
    seed = 14130450 + level
    op = law.opening(s, seed)
    books = journal.settle(s, op)
    require(journal.settle(s, op, reverse=True) == books)
    frozen = journal.settle(s, op, tick=False)
    return dict(
        level=level,
        seed=seed,
        native_sha256=hand.ports(s)[0],
        **audit(s, books, frozen, op),
        twin=twin(s, op, books)
    )


if __name__ == "__main__":
    print(json.dumps([trial(i) for i in range(3)], indent=2))
