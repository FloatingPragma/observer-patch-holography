# Do the free returns follow the particle experiment’s decay clock?

**2a and 2b.** X and Y each count the issues between receipt n−2
and receipt n+2. Write +1 for even, −1 for odd. Pair X at n with
Y at n+s and multiply the two signs. Pairing by a fixed integer
offset is a choice. The two parties can make the comparison later.
The count is unchanged on reversing the window with its issue
and receipt labels retained.

For each native opening, use the 12 starts n = 13 through 24 with
equal weight. We chose this reading by search. For a lag k compare
the sign at a start with the sign k receipts later. The table gives
the mean product, without subtracting means.

| Reading | 7 | 14 | 28 | 42 |
|---|---:|---:|---:|---:|
| X alone | −1/3 | −1/3 | −1/3 | 1 |
| Y alone | 0 | −1/3 | 1/3 | −1/3 |
| Joint, 32 settings | −1/3 | 0 | 0 | −1/3 |
| Joint, other 16 | 2/3 | 1/3 | −1/3 | −1/3 |

The settings are the four openings times s from −6 through 5. In
the last row s modulo three equals 2, 1, 1 or 0 for 19, 25, 22 or
28 respectively. X repeats after 42, so its signs cancel at this
lag. Over each shifted set of starts Y gives the same sum −4.
Every mixture of the fixed offsets independent of the start also
gives −1/3. These are overlapping readings on four books per site.

## Why this tests a proposed time conversion

Suppose a stationary description gives the same time-even reading
at every 14-receipt cut and a nonnegative self-adjoint transfer T
between cuts, as in the [particle comparison](../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/PROOF.md).
For a fixed reading f the third product mean would be
⟨f,T³f⟩ = ⟨Tf,T Tf⟩ ≥ 0. Even reflection positivity between the
two middle cuts alone requires a nonnegative product of reflected
windows. Both windows fit on opposite sides of that reflection.
Y fails separately, so shifting X cannot repair this test.

In the 32 settings with zero product means at 14 and 28, the
three signs a,b,c at lags 0,14,28 have uniform pair tables.
Each triple with abc negative appears twice and each positive one
once. Thus the mean of ac times the indicator of b positive is
−1/6. If the middle sign is itself a reading on the reflection
plane, this also violates positivity through that cut. Independent
fair signs give the same pairs and zero for this test.

## Which reversal is being tested?

Reversing each payment and swapping issues with receipts would
change the detector. It also fails as a replay of the same free
service. On 19, X’s receipts 18 through 20 come from Y, H and Y.
Their reverse would require three consecutive issues through only
two doors. Every three consecutive issues visit three distinct
doors by the [reference rule](../../../../../../../SPEC.md). At
each of X and Y on each opening, nine of the 54 triples starting
at receipts 13 through 66 repeat a payer. This excludes literal
reversal on the same contacts. An effective time reversal of a
coarser reading would need its own justification.

The correlation test excludes one stationary interpretation of the enrolled
frequencies. Repetition can also give an obstruction. For a
twelve-periodic sign word sampled uniformly, six steps of 14 return
the same sign. A positive self-adjoint contraction with that perfect
return must fix the reading, since only eigenvalue one can have sixth
power one. Any change under a two-position shift contradicts this
account if the repetition continues.
The test leaves open oscillatory motion, timing correlated
with the history and changes in the reading under time reversal.
There is no measured energy from taking the logarithm of a decay.
For example, with s = 0 on mask 19, moving the starts to 49 through
60 changes the 42-lag mean to +1/6. The early pattern has a limited
domain. Run `python3 -IBS reflection.py` for all four comparisons.
