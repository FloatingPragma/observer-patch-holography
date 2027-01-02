"""Frozen forecast on A. Register 8 independently at 21, 65 and 3 on matched copies.

Clear 98 and optionally another quiet release at 7, 98, 129 or 166.
After any setup silent at the four homes, predict full coverage, the
third receipt order at 65, the third payer and the two path totals
from each reader's first two payers and second report clipped below
at 54. The table is a timing hypothesis trained on the earlier panels.
"""

READERS = (21, 65, 3)
SETUPS = ((98,), (98, 7), (98, 98), (98, 129), (98, 166))
WAITS = {
    (0, 7, 0): 6,
    (3, 0, 3): 8,
    (3, 10, 25): 2,
    (7, 18, 7): 2,
    (8, 21, 8): 32,
    (8, 21, 38): 2,
    (21, 38, 21): 28,
    (23, 40, 23): 22,
    (38, 23, 10): 24,
    (40, 23, 38): 2,
    (40, 65, 42): 12,
    (42, 25, 42): 4,
    (65, 42, 65): 6,
    (65, 92, 65): 10,
    (92, 127, 92): 8,
    (92, 127, 94): 6,
    (127, 94, 67): 2,
    (127, 164, 127): 4,
}
# Reader, first two payers, second report -> third payer, P, L
PREDICT = {
    (21, 8, 36, 56): (38, 2, 30),
    (21, 8, 36, 55): (38, 2, 44),
    (21, 36, 36, 54): (8, 6, 34),
    (21, 36, 8, 56): (38, 42, 32),
    (65, 40, 92, 56): (42, 12, 8),
    (65, 40, 92, 55): (42, 12, 22),
    (65, 40, 92, 54): (42, 12, 58),
    (65, 92, 40, 56): (42, 38, 20),
    (65, 92, 40, 54): (42, 6, 70),
    (3, 0, 10, 54): (8, 6, 38),
    (3, 10, 0, 55): (8, 10, 2),
    (3, 10, 0, 54): (8, 10, 38),
}
