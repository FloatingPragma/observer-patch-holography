# Can the source be measured without the sender's route label?

[Coherent letters and two parity readings](logical_effects.md) · [A test of all 23 waits on H and Y](HELD_PHASE.md)

**2a · Yes, on the two calibrated programs.** The receiver can recover
how often each of six alternatives was sent, even with the mixture
withheld. One sharp pair reading per delivery also suffices to reproduce
the public activation at a specified aperture. Three deliveries of the
same hidden classical choice suffice for **one growing journal** with
the original eight disclosure probabilities. All outcomes count.

**2b · What this changes.** The [entropy](ENCLOSING.md) and
[spatial](STATION_RATIO.md) comparisons can start from measured
frequencies. The inverse does not supply individual paths. Turning the
journal into physical area, and the [clock](RECORD_CLOCK.md) into
a test of free motion, still needs independent calibration. The
experiment predicts no new value of Newton's constant.

[Design](UNTAGGED_PLAN.md) · [Sharp comparison](untagged.py) ·
[Counts](untagged.json) · [Three-delivery reader](route_prefix.py) ·
[Journal](route_prefix.json) · [Independent tests](test_untagged.py) ·
[Finite algebra](Untagged.lean)

## An observer can test the route at the destination

Use the [World opening](../world/README.md) on fork 204, v5 Level 202
job `20261216-v5-r13952-02`, shot 0. The receipts identify the manifest
and extract by SHA-256. Add 1600534000 to the home suffixes in order
D, B, A, C, X, Z, U, T = 782, 777, 730, 731, 728, 776, 729, 550.
Use the [two balanced deliveries](../../research/holography/common/settled/scatter/RADII.md)
of 54 visits and both complementary exposures. The three letters are
the DB and AC differences and the XZ sum. The first two are active.
The source chooses a route, centre or plus, and a letter. Only the
pair reports after the receiver's operation go into its estimator.

These are simulated follow-ups conditional on stock and preparation.
On each fresh delivery the receiver chooses a word to undo, reversing
its order and replacing each turn by three turns. This costs 162 visits.
After that, compare the local vacancy reports on DB, AC, XZ and UT
and keep the unique occupied pair. Each completed delivery and read
uses 54 forward visits, two exposure appointments with four turns
and 162 inverse visits. These count operations on the supplied copies.
The observer records one terminal answer per copy. We do not identify
the visit count with elapsed proper time.

The [integer check](test_untagged.py) multiplies the complete words
on the eight homes using Gaussian integer numerators, retaining the
common normalization. On each edge the new difference is $-i$ times
the old difference, with the sum unchanged after the common electric
phase is removed. A matching inverse returns the letter with certainty.
A wrong inverse returns the same pair with probability $5/8$ and
each of the three other pairs with probability $1/8$. This includes UT.

Let $a_j,b_j$ be the **joint** frequencies of letter $j$ and centre,
plus respectively. Subtract the UT frequency from each letter frequency
in the centre inverse run and call the results $x_j$. Do the same in the
plus run to get $y_j$. Then
$$
 x_j=a_j+b_j/2,\qquad y_j=b_j+a_j/2,\qquad
 a_j=(4x_j-2y_j)/3,\quad b_j=(4y_j-2x_j)/3 .
$$
Use independent banks with the same preparation distribution.
No reported frequency is clipped. Lean `undo` verifies the inversion.

We tested both signs of the original transfer and load plus the unequal
mixture below. Each bank uses $2^{26}$ completed copies. All 30 recovered
frequencies were within .000287. Use the estimates to predict a separate
**minus** inverse, which appears in neither determining equation.
Its largest error across the five preparations was .000217.

| Unequal mixture | DB | AC | XZ | UT |
|---|---:|---:|---:|---:|
| Inferred centre | .031176 | .218661 | .124714 | |
| Inferred plus | .249996 | .281209 | .093920 | |
| Predicted minus answer | .046819 | .046819 | .593635 | .312403 |
| Observed minus answer | .046882 | .046849 | .593787 | .312483 |

The hidden proportions in the first two rows were $(1,7,4,8,9,3)/32$.
The minus detector tests a projection of the recovered distribution.

**A control on coherence.** Feeding the equal coherent sum of the two
active letters into either route gives the **same** delivered vector
after both exposures, up to a common phase. The integer check verifies
this equality. No receiver with only that vector can recover which
program was used, even given further identical preparations. The
six-frequency statement requires a classical mixture of the specified
letters. A provenance record would give additional information.

## One reply per delivery

Freeze the measured retention probabilities $u,v$ for centre and plus
at each of the three apertures. Choose an inverse with probabilities
$w=(5/8,3/8)$. Score DB and AC as positive and XZ and UT as negative.
The wrong inverse halves the mean sign on each letter. Use
$$
 k_0=(4u-2v)/3,\qquad k_1=(4v-2u)/3 .
$$
Keep the sign with probability $|k_i|/w_i$ on inverse $i$, reversing
it when $k_i<0$. Otherwise draw a fair sign. Split a final positive
reply equally into D and B. Record a negative as blank. Every copy
has a reply, including every UT. Lean `randomize` checks its mean.

This is feasible whenever $|k_i|\le w_i$. Half the difference of any
two mean output signs is bounded by one. Comparing an active input to
a blank forces the two contrasts times their selection probabilities
to equal $k_0,k_1$ (Lean `unique`). Thus $|k_0|+|k_1|\le1$ is necessary
and sufficient if the mix is free. Here the largest conditional
retention is .9061. For an ideal aperture of .98 the sum exceeds
1.03, beyond this pair of single-copy measurements.

On equal D and B mixtures this gives the full
[replacement distribution](ENCLOSING.md). On the unequal control
only the activation probability is preserved. The table gives
entropy differences over $2/16$ in bits per unit change. The guessed
control applies the original weights to the selected inverse without
correcting for wrong answers.

| Aperture | Load | Transfer | Transfer with guessed route |
|---|---:|---:|---:|
| 3/4 | .26811 | .18349 | .06142 |
| 7/8 | .47488 | .11513 | .05764 |
| 15/16 | .61753 | .07748 | .05859 |

These are separate settings. Their entropy slopes have exact
probability predictions, $(u+v)/2$ and $(u-v)/2$, since the binary
entropy about a half is even. Each of the 15 activation rates fell
within .000158 of prediction. Every guessed control missed by
more than .0008.

## The spatial prediction with the sender's route withheld

Use only the two sharp banks and the announced separation of the
source settings, $2t=1/8$. Let $a,b$ be the positive-arm minus
negative-arm differences of the fractions that end at DB or AC
under the two respective inverses. The signed frequency formula
gives the change in activity above the balanced reference
$$
 J_{\rm inner}=(2a-b)/(3t),\qquad J_{\rm outer}=(a+b)/(3t).
$$
These are the centre contribution and the total. The unlabelled
receiver uses no station counts, supplied route fractions or odd
counts to obtain them. In the [survival relay](../../research/holography/common/settled/survival/FLUX.md)
each stopped path crosses each intervening edge once net. Multiply
the two currents by $\sin(\pi/24)/(\pi/24)$ under the registered
gain. Integer continuation counts give a correction below $10^{-13}$
per unit current on both intervals.

| Intervention | Stations | Predicted | Independent spatial reading |
|---|---|---:|---:|
| Transfer | 4–8 | .49738 ± .01277 | .49798 ± .02908 |
| Transfer | 14–18 | −.00057 ± .00851 | −.00001 ± .02083 |
| Load | 4–8 | .50002 ± .01277 | .49905 ± .02908 |
| Load | 14–18 | .99682 ± .00852 | .99712 ± .02083 |

[Calculation](blind_flux.py) · [Receipt](blind_flux.json) ·
[Checks](test_blind_flux.py). Each difference uses two proportions
with error .0004. The spatial errors come from the
[existing station bank](station_input.json), adding less than
$1.4\,10^{-8}$ to the sampling failure bound. This is a retrospective
prediction for independently sampled records of the same preparation.
The spatial relay itself still uses its prepared starts. The two
receivers agree on the calibrated flux. The conversion of that
flux into physical attraction remains open.

## All eight apertures of one journal

The stronger test gives H a single
[first disclosure](../../research/holography/common/settled/inclusion/README.md).
Each block contains three independently prepared deliveries of
**one common classical route and letter**. Use centre, plus, plus
inverse in that order. No preparation flag reaches the receiver.
Call the three outcomes $a,b,c$ and call DB, AC and XZ real letters.

* If all match on a real letter, keep it with the route undecided.
* If $a$ is real and either $b\ne c$ or $b$ is UT, certify centre and $a$.
* If $a$ is UT and $b=c$ is real, certify plus and $b$.
* Otherwise wait permanently. Do not discard these attempts.

For centre and plus respectively, the common-letter probabilities
are $e=(25/64,5/8)$, and certification has probabilities
$f=(37/64,1/8)$. For instance on centre the two wrong inverses must
both agree on the same real letter to prevent certification. That
has probability $(25+1+1)/64$.

For each slot $j$ take the two increments $d_{ji}$ in the frozen
24-bit cumulative disclosure table. On an undecided match choose
slot $j$ with probability $g_j=\min_i d_{ji}/e_i$. On certificate $i$
choose it with probability $(d_{ji}-e_i g_j)/f_i$. Choose just once.
Any probability left over gives permanent waiting. All three sums
are at most one. For example $\sum g_j=.97162121$. Rational tickets
can be sampled using independent fair AC comparisons with rejection.
The simulation samples the resulting multinomials. Random-bit costs
are separate from the deliveries.

The reported slot probability on each true input is therefore exactly
$d_{ji}$ and the reported letter is correct. The exact fraction check
covers all six inputs and 64 transcripts per input. The prefix at
every aperture includes precisely the reports already revealed by then.
Across the five fresh banks of $2^{26}$ blocks the largest cumulative
letter error was .000126. The exact statement applies to the registered
conditional probabilities. Repeating one unknown quantum preparation
from a single copy is unnecessary. The sender must be able to repeat
its **classical** setting. This multiplies the active exposure and
delivery costs by three per block. An energy comparison that counts
all three needs that normalization.

**Minimum in this class.** The first cut must disclose each centre
letter with probability .171561 and no plus letter. A transcript can
contribute only if it rules out all other inputs. The test exhausts
the 32 choices of first inverse and second inverse conditional on its
four answers. For every strategy the eligible probability per centre
letter is at most 1/8. Randomization cannot increase the bound.
Three deliveries are minimal with these two inverse and sharp pair
questions. A [joint measurement](collective_route.md) on two copies
would suffice with more apparatus.

**Uncertainty.** Treat the calibration tables as frozen and the
preparations as independent between blocks. At most 512 checked
proportions (sharp outcomes, public activation and cumulative letters)
have simultaneous error .0004 with failure below $5\,10^{-7}$ by
Hoeffding and a union bound. Propagating that band gives .0016
per joint frequency. For the held minus bank multiply this by the
absolute row sum of its probability matrix and add .0004. The
reported observed errors are smaller. These are sampling bounds
on those proportions. The entropy values are descriptive.
The exact channel identities are conditional on the calibrated
probabilities. They do not bound errors in the physical interpretation
of those calibrations.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.untagged"
.venv/bin/python -B -Werror -m "$p.route_prefix"
.venv/bin/python -B -Werror -m "$p.blind_flux"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_untagged" "$p.test_collective_route" "$p.test_blind_flux"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_26/Untagged.lean
~~~
