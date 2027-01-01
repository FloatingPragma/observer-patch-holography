# What can two neighbours agree on?

**W and P, or W and Z, can recover their own last payments to N at
every fourteenth receipt.** This works for any finite concatenation
of [the 144 transitions](README.md). Give them just their two complete
books from commissioning. Each last payment is the final operation of
that leaf in the cut’s causal past, since the other buyers never relay.

The observers need the experiment’s rules and the fact that recording
ends at a complete block. They need no donor list, block count or clock
conversion. They may disagree with another reconstruction about how many
issues N made before that same receipt.

## Finite comparison

Compare any two candidate histories one block at a time. Keep both
starting reports and, for each leaf, cancel the matching prefixes of
the two words. An unequal next symbol rules out the pair forever.
Otherwise keep the unmatched suffixes and a flag for any difference in
the two last-payment positions so far. To compare positions add each
old suffix length to the new block’s local position. The cancelled
prefix contributes equally on both sides.

Trying all 16 × 16 choices at every reachable comparison exhausts 59
states for W and P, 47 for W and Z. No flagged state has all suffixes
empty. Neither history can contain a whole extra block when the books
agree, since every suffix is at most six entries and each block adds
more than six. So any complete parse gives the same last payments.

**Completion matters.** In each comparison eight flagged states can
continue indefinitely without a symbol conflict. Thus even arbitrarily
long matching prefixes can leave an earlier cut ambiguous.

Run `python3 -IBS pair.py`. The [finite check and decoder](pair.py)
verify the comparison and recover 2,305 cuts on each longer tour,
checking them against the three-leaf answers. Operation numbers start
at one and include commissioning.
