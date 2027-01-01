# Six directions locate N’s next cut

**2a and 2b · Bounded Level 202.** W, P and Z can reconstruct every
fourteenth receipt in N’s [driven experiment](../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/README.md).
For each block each neighbour reports only whether its first operation is
an issue and whether its tenth is a receipt. All six operations have paid
paths into N by its **ninth** new receipt. The experiment does not send
those six bits together. This is a forecast from earlier records checked
after the observers compare books.

## How it works

The known preparation commissions W once. Each block has three parts,
with selected donors d, e, e. Each selection is followed by six grants
to N. A prescribed correction closes the block. Each grant runs through
to a buyer. The decoder gets the procedure and initial door settings.
It receives no donor list, controller marks, total block count or N book.

Each payment from N gives the receiving leaf two operations, a receipt
and an issue. Selecting that leaf adds a single issue at the start of
a part. In all 144 cases the first part occupies 6–9 operations per
leaf, and the first two together occupy 12–17. Thus operation ten lies
in part two. Each selected issue reverses the parity of subsequent
receipts. For a leaf X the rule is

    first operation is an issue      if d = X
    tenth operation is a receipt     if exactly one of d, e equals X

If no leaf was selected, the donor was N. This recovers d and e, hence
the whole block. Advance each leaf by its own predicted length and repeat.
For nine starts and sixteen pairs per start, the last required leaf
operation has reached N’s causal past by receipt eight in 72 cases and
nine in 72 cases. No shared clock is needed.

## What the reader predicts

Run `python3 -IBS check.py`. The [check](check.py) verifies 8,090 cuts,
counting both mountings of the short and longer tours and three donor
rotations. The rotations and repeated mountings share commands.

Pass the [reader](read.py) `decode(words)` a dictionary keyed by W
(32670721), P (33363969), Z (33358343), or the three books in that order.
Each book starts with commissioning and uses bytes or hex. After each
forecast the reader checks the complete leaf words for that block.

* `report` is the four-position report decoded independently at N.
  `n_receipt` and `confirmed_by` are lifetime receipt numbers at N.
  `n_position` and `n_issues` count operations and issues since the
  start of commissioning through that receipt.
* `w_past` is the last W operation proved earlier by payment paths.
  `w` counts W operations through the cut in the laboratory’s serial
  ledger. `w_end` counts through the correction’s final buyer. P and Z
  use the same convention. These three counts may differ.

## What would break the reconstruction?

Even all three nine-operation prefixes can agree. At start (0,0,0,2),
WN and WW put the cut at N operations 52 and 49 within the block.
To recover the whole pair from the first ten entries, each leaf X must
distinguish NN, NX, XN and XX when the other two prefixes agree. Of 864
single direction flips, 540 give an impossible pair and 324 give a wrong
forecast detectable by checking the complete block.

Even two complete leaf books can miss N’s cut. From commissioning, PN
then NZ and PZ then NN give identical W and P books and the same final
settings. The first cut differs by four N issues. W and P can still locate
[their own last payments to N](PAIR.md) at every cut. If the correction order
is relaxed in window 43 of the longer tour, swapping two grants can move
N’s cut by one issue while preserving **all three** exterior books.
The forecasts rely on the registered procedure. They supply counts and
order. A physical duration still requires an independent comparison.
