# What pays for the junction?

## Supply the four banks

Use the [occupied banks](../port_motion/BANK.md) with the
[separate receiver settings](../port_motion/HANDOVER.md).
Only the near seats move. Merge the two outgoing source feeds
at a three-port splitter. From one trunk divide between AB and
CH, then between the two banks on each branch. The splitters
have zero exterior. Give each source feed and final edge a
length-one [rail](../matched_supply/SUPPLY.md) and each shared
edge a length-two rail. On the left use one unit of three per
excess at each cut in the incoming orientation. Conjugate on
the right. The source pair can feed A and B independently.
During a crossing the trunk and both source readings stay fixed.
Every bank has 24 or 25 stocks. The occupied backgrounds wait.

For admitted increments x,y and bank increments a,b,c,h the
feed readings in units of one increment are

    x, y, x+y, a+b, c+h, a, b, c, h.

The [enumeration](payment.py) checks x+y = a+b+c+h in all 15
admissible words and both orientations for all 120 directed
changes of two bits. This includes changes outside the selected
histories. The nine rails have 60 holders. The sum of squared
feed and rail fields is 573 throughout. A bridge between an
occupied bank and a vacancy applies the two-count exchange on
corresponding seats. Its payment changes the path through the
tree. No separate path copy survives.

## Keep the work coherent

Before routing, each near tip costs δ = 9/108 above its home.
Put a temporary length-one rail at each of the 48 near tips.
Its forward motion releases 9 squared units. Move each rail
forward exactly when its tip is full. Keep this matching during
transfers, including the flips. The tip increment and rail
change cancel on every basis input. Together these temporary
rails use 240 holders.

Initially load the released price into two further length-one
rails at H. These ten holders store kδ, where k is the total
number of occupied near tips. Use the first k rails in order,
starting both at the cheaper end. The meter needs only k, never
the bank of origin. The [calculation](payment.py) uses the
actual price differences of the two rails. On the aligned
inputs the mean stored amount is .07814625 phase units.

Each active gate switches on g(I−T), evolves under that term
and switches off. Its expectation is conserved during the
exposure, so the two switch contributions cancel. All paid
instantaneous flips during routing preserve the combined
electric price. The fixed meter stores the entry price while
the instantaneous number of tips can change. Each complete
bearing operation restores the seat type of every input.

Allow 68 matched counts to orient B, including the idle choice.
Each crossing has six such windows for the appended word and
the inverse registration, padded by waiting. It also has two
counts for the bridge. Over six crossings the meter is held for

    T = 68 + 6(6·68 + 2) = 2528 counts.

Both paths restore k. Reverse the loading against the outgoing
tip count, resetting the two meter rails and detaching the
temporary supplies. The meter has contributed exp(−ikδT).
Flip both occupied banks from home to tip and vice versa,
wait T counts and flip back. The two boundary flips cost
(2−2k)δ and its negative. Their net work vanishes. The wait
contributes exp(−i(2−k)δT). Thus the total phase is common.
The [full input check](test_junction.py) covers all 576
ordered seat pairs on both terminal permutations.

The coherent controls, simultaneous paid writes, switch timing
and reference are supplied. H needs the spoke readings and
reversible instructions for both lists. The histories are
controlled by a single path bit. The word can be uncomputed
from the chosen spoke and the changed occupations by toggling
that spoke. The path bit is read by interference. The accounting
covers the electrical meter reset and signed switch work. It
does not price constructing the apparatus or erasing the
final classical detector and filter records.

## Which stock reaches the terminal readers?

On aligned copies let ρ be the input density at one arm after
tracing its independent partner. With the odd sign the
unnormalized marginal of the difference port is (ρ+ρ²)/2.
The sum gives (ρ−ρ²)/2. This follows by expanding the two
amplitudes and tracing the other bank and both partners.
The [experiment](experiment.py) contracts the labelled remote
indices before taking the traces. Their sum recovers ρ, so
the two unnormalized work readings add to the incident work.

The aligned difference probability is at least 1−ε since the
purity is at least (1−ε)² at the single-stock contamination
bound ε. Conditioning changes any probability by at most ε
relative to the outcome average. Use the [single-stock
bounds](../port_motion/HANDOVER.md) with this allowance inside
the numerical margins. For the [exchange tests](TEST.md) use
the joint bound √(2ε) plus 10⁻⁸. The additional statistical
radius .00003880 covers fewer than 2048 simulated marginals,
including both sets of filter flags, by a two-sided Hoeffding
bound at family risk .01 with 2³² trials each. Retain the
separate colour, source and calibration risks. The terminal
draws are conditional on preceding flags. The cost of the
refusals is included per emitted stock in each filter record.

A permanent copy of k leaves the two histories indistinguishable
at fixed output, so the sign test survives. On tracing B, its
two seat indices must agree. Different tip indices at A hence
give distinct values of k, removing the home to tip coherence.
Omitting the final echo instead rotates this coherence by δT.
Both controls change the price measured by A.
