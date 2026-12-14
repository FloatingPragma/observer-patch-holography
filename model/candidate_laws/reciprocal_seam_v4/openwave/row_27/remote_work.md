# Can one receiver weigh the response of a moving source?

**On this four-holder release, a neutral phase pulse at 925 and six terminal comparisons at 950 determine the source's stationary duration price.** They also predict the work of switching to the donor and two held responses at a seventh stop. One pair of preparations has indistinguishable individual charge and occupancy tables and a price gap of .00570844 radians per count. A different pair has equal price and different pulse responses. A single phase response would give a misleading scale.

[A 14-count comparison without averaging](pulse_time.md) · [Data and coefficients](remote_work.json) · [Calculation](remote_work.py) · [Direct propagation](test_remote_work.py) · [Test without averaging](test_unaveraged.py) · [Action and calibration](../row_26/visit_balance.md)

## What the two holders do

Use the [three ordered visits](neighbour_phase.md#signal-and-reference) from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to every address. Prepare one colour and one neutral upper among 917, 919, 925, 950 with the registered electric writes, fixed exterior, no transverse update and no other live stock. The visits are A on 917–925, B on 917–950 and C on 919–917. Every member counts its own continuing records including waits. These are simulated experiments using supplied preparations and alignment.

1. At the start of a sweep, after the preparation below, 925 applies a phase +π/2 to the alternative where it holds the upper. Repeat with −π/2 on independent copies. Record no occupation at the sender.
2. At count 2, 5, 8, 11, 14 or 17 after the pulse, 950 reports colour, upper or vacancy. Use a fresh copy for every stop and sign. For each of colour and upper subtract the negative-phase frequency from the positive-phase frequency. The denominator is all attempts. The vacancy difference is minus their sum.
3. Put 1 before these twelve differences in time order, colour first. Multiply by the deposited four-row decoder, dividing the coefficients by 10⁹. Withhold count 20 and the direct work readings. Test each prediction on fresh copies.

The price is that of the **unperturbed** preparation averaged over the three visits, in the convention of [the local action](../row_26/visit_balance.md). Each direct measurement sums the mean electric squares divided by 108 and the odd exchange frequency times π/2. The switch value is C minus A. The two settings of the analyser are supplied. No phase reference held outside the junction is used for this readout.

## Derivation of the receiver

The one-sweep operator F has twelve simple phases by the [line check](../row_26/test_visit_balance.py). A stationary preparation has probabilities pₖ on these lines. Let P record the presence of the upper at 925 and B be a selected outcome at 950 transported back to the start by the unpulsed turns. The pulse is I + (exp(iφ)−1)P. Its opposite-sign probability difference is the mean of 2i sin(φ)(BP−PB). At π/2 this is twice the slope at zero for each line. The comparison measures the linear response exactly on the stated apparatus. It does not equate the finite energy of a pulsed copy with that of the original.

Compute each difference on every line from the registered turns and precede the twelve rows by ones to get Z. The data vector is Zp. The least singular value of this numerical matrix exceeds .0183. For the four desired line readings Y, the decoder is Y Z⁺. Its rows predict mean price, C minus A, and the two held differences. The [tests](test_remote_work.py) check all twelve columns, with maximum residual below 10⁻⁸ for the deposited coefficients. Absolute error ε in each terminal rate contributes less than 54ε to each forecast before adding numerical error. With ε = 10⁻⁶ the two different mean prices below are resolved. This assumes the same sector, preparation, wait distribution and contact calibration. The response map would have to be recalibrated for another guide.

**Why six stops?** On the full simplex of stationary line weights, omit any one of the six contrast pairs. The remaining rows and normalization have a null direction. The positive and negative parts of that direction, separately normalized, give identical retained contrasts and mean prices separated by more than .042 in every omission test. This establishes necessity within this six-stop contrast protocol. It does not establish a minimum among other instruments or uses of the individual raw rates.

## Preparing the stationary comparison in finite time

A supplied random number of **whole sweeps before the pulse** makes this readout apply to the conserved part of an arbitrary input on the same twelve words. For each unordered pair of sweep multipliers let a ∈ (0,π) be their smaller angular separation, m = ceil(π/a). Draw a wait from 0, m−1, m with relative probabilities

    sin a,    −sin(ma),    sin((m−1)a).

These weights are nonnegative and have zero complex mean for the relative phase at that gap. Add the 66 independent waits. The characteristic function of the sum is the product of the factors. Every distinct pair of lines loses its cross term exactly under the ideal calibration. All diagonal weights are retained. The resulting ensemble is stationary. This does not require any single trajectory to converge. The delay is outside the terminal register.

The largest possible delay is 2,614 sweeps, each three matched counts, before the terminal test. Thus six stops does not mean a complete weighing within seventeen counts from an arbitrary launch. If each relative angle is in error by at most δ, the residual relative factor is bounded by 2614δ using the maximum support. For a normalized input the trace norm of the residual coherence is at most 11 times this, by summing the off-diagonal magnitudes. Include the corresponding error in the probability budget. The [direct check](test_remote_work.py) sums every possible delay by successive propagation in the placement basis. It does not use the stationary populations to compute the raw terminal readings.

## Two matched comparisons

The receipt lists each draw as integer weights summing to 10¹² on the twelve sharp placements, in the order `917,919,925,950`. Entries 0,1,4 are vacancy, colour and neutral upper. The mixtures were selected using the source equations to test different prices with a common local table, and to test equal price with a different response. This is an instrument check. The coefficients of the decoder come from the action on all lines without fitting these four mixtures.

| Draw | Mean price | Upper difference at 2 | Held colour at 20 | Held upper at 20 |
|---|---:|---:|---:|---:|
| 1 | .661729145 | +.020478916 | −.007124684 | −.001804603 |
| 2 | .667437582 | +.029607013 | −.006178105 | −.003068832 |
| 3 | .658211915 | −.031558710 | +.004710579 | +.000932764 |
| 4 | .658211915 | −.028909418 | +.006561865 | +.000292206 |

On the prepared ensemble, draws 1 and 2 agree at each holder on colour and upper frequencies at all three offsets within 10⁻¹⁰. So do 3 and 4. The mean price changes by less than 10⁻¹⁰ at each switch on all four. This controls mean work and leaves individual fluctuations possible. The electric terms match within each pair. On the first two the odd frequencies are .413991503 and .417625607. On the last two they both read .411596745. A receiver sensitive only to the first pulse could therefore respond to differences other than the price.

## Failure controls

Without the waits the sharp mixtures are insensitive to both pulse signs at launch. All signed rates vanish even when the actual first-cycle price changes by more than .157 at the donor switch. Waiting exactly one sweep instead produces a held prediction error above .23 on one upper or colour comparison.

[Two further preparations](test_unaveraged.py) even match all 24 unaveraged raw rates used for calibration and 24 individual frequencies. The construction subtracts the measured span from the conserved duration price and adds or subtracts a small multiple of the orthogonal residual to the uniform distribution operator. Their unaveraged count-20 upper responses differ by about .03957. With the same finite wait protocol the receiver obtains mean prices .84185722 and .49028786 and predicts both held signals on both preparations.

Finally, adding a common phase per count to every turn leaves the entire receiver experiment invariant. Only price **differences** have a reference supplied by these records. The duration convention fixes the displayed offset. This is neither a rest mass in physical units nor an optical delay. A gravitational interpretation requires an independent regional stress calibration and a light and clock response on the same geometry.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -W error -m "$p.remote_work"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_remote_work" "$p.test_unaveraged"
~~~
