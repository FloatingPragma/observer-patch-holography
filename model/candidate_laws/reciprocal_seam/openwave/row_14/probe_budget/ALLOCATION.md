# Does the total work decide which end of a link pays?

**Two nonnegative accounts agree on every whole release and both
calibration experiments. They give opposite answers for the nine
holders.** The [equal-share comparison](README.md) is sound on its
specified meter. Identifying that reading with the complete energy
carried by a released body requires a further implication.

This is a sensitivity check after reading the equal-share result.
I tried several endpoint orderings and selected a reversal. Its
purpose is to disprove uniqueness in a broader class of accounts.
There is no claim that the law chooses this ordering.

## Same records, different assignment

Use the [same 105 enrolled links](../partner_profile/readings.json)
and [four releases](../../row_13/uniform_release/readings.json) of
Level 1, release `20261203-electric-seams-v1`, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
For each of the 81 sharp charge words on each preparation retain
the original calibration, orientation, free wait and all face shares.

Compare two ways of assigning each nonnegative effective link square
to the two owners. The original meter splits it equally. In the
alternative, award it to the endpoint earlier in the list upper,
colour, vacancy, lower. Split ties equally. If a lower has three
colour neighbours, split all of its links equally. The owners can
compare the relevant stocks by their load and electric readings.
No species name, owner number or probe flag enters the rule.

Both accounts conserve every total, even on a single word. Each
gives zero on the blank chart with one upper. With a lower against
its three colour neighbours the only nonzero gradient links are the
three shared at that lower. The exception gives the original local
price of 1/12, summed price 1/6 and identical individual shares for
every colour choice. The exception was chosen to preserve this
control. The argument about additive stock offsets in the original
comparison still holds. This alternative depends on both endpoints.

| Nine holders, after any free wait | Equal shares | Alternative |
| --- | ---: | ---: |
| N7 | [0.49658874, 0.49686781] | [0.49159766, 0.49190215] |
| P9 | [0.41255339, 0.41278088] | [0.49269935, 0.49294233] |
| N7 minus P9 | [+0.08380786, +0.08431441] | [−0.00134467, −0.00079721] |

One local comparison distinguishes the assignments. On the P9 word
(1,1,0,1,0,1,1,1,−3,−3) in the listed order the neighbours of 9
are 6, 11 and 37, with readings (1,0,1). Every neighbour precedes
the lower. The alternative gives owner 9 no link shares, leaving
at most 0.000000157 in face terms by the per-word residual bound.
Equal sharing requires at least 1/12. An independent measurement of
the work carried away with that stock could test a proposed physical
identification if the other contributions were separately bounded.
Recomputing either sum on the same input cannot decide that question.

## Independent arithmetic

[The calculation](allocate.py) grounds the Laplacian at 0 and
independently enumerates all minority positions and internal slots.
It uses the previous release totals and residual bounds as inputs,
checks every divergence and recomputes every minimum-gradient mean.
For each word let H be the diagonal fraction of each link assigned
to the nine. Both assignments obey 0 ≤ H ≤ I. Project Hg onto the
divergence-free subspace separately for each word. The same
[Cauchy bound](README.md#why-the-bounds-hold-at-any-wait) applies
because H is fixed by the word and no free step changes the word.
The code checks the divergence and orthogonality identities exactly
and rounds square roots upward on a 10⁻¹⁴ grid. These bounds apply to
expected displacement work on the specified preparation. They leave
the choice of centre and the rest-energy identification open.

From the repository root with NumPy and SymPy, verify the
[receipt](allocation.json) with

```sh
d=model/candidate_laws/reciprocal_seam/openwave/row_14/probe_budget
python3 -B "$d/allocate.py" | diff - "$d/allocation.json"
openssl dgst -sha256 "$d/allocation.json"
```

SHA-256 `17281ff182588f7187ca180023b0a0cc457e7bfd6043e17743b7008b5d033b7c`.
