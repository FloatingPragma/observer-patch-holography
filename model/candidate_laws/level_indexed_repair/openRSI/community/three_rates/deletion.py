"""Check the four-question part of DELETION.md with a control changing V."""

from collections import Counter
from itertools import product


def classify(word, v, const_i, const_h):
    # h signs first. V_i may differ between the two physical answers at h.
    def demand(h, i):
        z = h ^ v[0]
        w = i ^ v[1 + z]
        return word[2 * z + w]

    same_h = all(demand(0, i) == demand(1, i) for i in range(2))
    same_i = all(demand(h, 0) == demand(h, 1) for h in range(2))
    if same_h and same_i:
        rule = "insert j"
    elif same_h and const_i:
        rule = "delete h"
    elif same_i and const_h:
        rule = "delete i"
    else:
        rule = "other"
    # In the delete-i event m_i need not be constant. Deletion still gives G.
    special = rule != "other" or const_i
    return rule, special


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    words = list(product(range(2), repeat=4))
    for a, b in product((False, True), repeat=2):
        counts = [
            Counter(classify(w, v, a, b) for w in words)
            for v in product(range(2), repeat=3)
        ]
        assert all(c == counts[0] for c in counts)
        c = counts[0]
        assert c["insert j", True] == 2
        assert c["delete h", True] == 2 * a
        assert c["delete i", True] == 2 * b
        assert sum(n for (rule, special), n in c.items() if special) >= 2 + 14 * a
    # Keeping D_j fixed can change the rule, requiring the conditional average.
    w = (0, 1, 0, 1)
    assert classify(w, (0, 0, 0), True, True)[0] == "delete h"
    assert classify(w, (0, 0, 1), True, True)[0] == "other"
    print("All eight V patterns agree after averaging D_j. Fixed-D_j control differs.")


if __name__ == "__main__":
    main()
