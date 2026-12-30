"""Fixed treatment panel. Keys never enter a station's detector."""

from itertools import product

ANCHORS = {
    2: (544, 0, 4), 3: (1002, 0, 6), 4: (5872, 1, 6),
    5: (16488, 1, 6), 202: (3568208, 1, 12),
}


def releases(level):
    n = ANCHORS[level][2]
    k = n - 1
    straight, flipped = "I" * k, "X" * k
    words = {straight, flipped, ("IX" * k)[:k], ("XI" * k)[:k]}
    if level in (2, 3):
        words.update(map("".join, product("IX", repeat=k)))
    for i in range(k):
        for c in "XT":
            words.add("I" * i + c + "I" * (k - i - 1))
    for word in sorted(words):
        for delay in ((1, 0), (0, 1), (0, 0), (1, 1)):
            for present in ((1, 1), (1, 0), (0, 1)):
                if sum(present) == 1 and word not in (straight, flipped):
                    continue
                key = f"{word}/{delay[0]}{delay[1]}/{present[0]}{present[1]}"
                yield key, word, delay, present
