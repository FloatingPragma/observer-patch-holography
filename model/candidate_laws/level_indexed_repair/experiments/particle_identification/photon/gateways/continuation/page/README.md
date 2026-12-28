# An upstream clock reaches W before the shutter closes

**2a · W can read a launch-dependent clock on the original flight while every compact payment word at W stays fixed for that arm.** A different five-grant preparation reproduces the complete receiver and clock records without a single issue by X. One additional reading at the first relay distinguishes all six pairs of histories.

## What W receives

Use the [two three-contact arms](../../isolated_receiver/README.md) from X (32670726) through a first relay A and intermediate payer M to Y (32670751). Y pays W (32670746). The three neighbours that can initiate a burst have no mark. Put bit 1 at X, bit 2 at 32670744, bit 4 at 32670748 and bit 8 at Y, unchanged across all six input and arm choices. The original two shutter grants and three burst grants suffice.

In the [ordinary receipt rule](../../../../../../service.c#L33), a recipient first seals a page if its labels grow to exactly two. It then copies missing pages from the payer. The burst, which carries zero bits, can fill a vacancy at M and advance its clock once. On the active arm X's bit reaches M via A. M now seals a page. Y's third bit lets this original pass through Y to W. The [native replay](deliver.py) reads the retained page at each credit at W. The [independent reader](read.py) reconstructs it from the paid tickets and opening marks.

| Input at X | Arm 0 through 32670723, writer 32670744 | Arm 1 through 32670725, writer 32670748 |
| --- | ---: | ---: |
| 0 | 2 | 1 |
| 1 | 1 | 2 |
| 7 | 1 | 1 |

The entries are the **writer's local credit** on the page that W holds on **its second credit**, after the opening payment and before its third, closing credit. One exposure answers a binary question. Repeating the same preparation on the other arm completes a three-way reading. The clock record comes from a station that could have received the initial burst.

All [thirty exposures](books.json.gz) reproduce on both collars. All unmarked ticket sequences agree with the earlier runs. The [predicted controls](PLAN.md) locate the clock report.

* Removing Y's bit causes Y and then W to create local originals. W reads its own credit 2 on every input.
* Moving that bit to W makes W keep Y's original, dated 1 on every input.
* Leaving X vacant removes the science payment and page. Delaying launch instead delivers the original on W's third credit, after closure on its second.

## A substitute flight with the same original

In [six new controls](control.json.gz), omit the burst, leave X vacant and put bit 1 on both first relays. Start both intermediate payers vacant. Fill each by a direct grant for a reading of 1, or through its other neighbour for a reading of 2. At 32670769's first closing-line credit fund the selected first relay directly. Both preparations use five grants including the shutter. The extra choices are supplied to test what the receiving panel can exclude.

Y, W and every station on the two shutter lines have identical local entries and retained originals through clearance in each matched comparison. X never issues. On arm 0 its only receipt is causally **after** W's science receipt. On arm 1 it has no event at all. The page at W names the actual intermediate writer and its actual clock in both histories.

**Ask A for the credit on the bit-1 payment that led M to write.** In every original flight A issues at credit 1 after receiving from X. In every substitute A issues at credit 0. Both verdicts are dated positive payments. The difference is absent from W's original. The two funding histories can be distinguished by comparing that additional record on the same exposure.

## Can the page reveal the input while hiding the arm?

For the six prompt burst preparations there is a sharp bound. Take uniform independent arms and inputs. Allow arbitrary fixed opening masks with the three burst payers silent and all pages initially empty. A random choice of masks must be independent of both choices. Use the ordinary contacts through W's second credit. Give the reader W's local history and its retained pages including writer names. Let \(S_I,S_A\) be the optimal probabilities of guessing input and arm, respectively. Then

\[
S_I\leq \tfrac23 S_A .
\]

The checker exhausts the receipts in the causal past of that credit. Besides the opener and the path through X, A, M and Y, the only possible extra receipt is the silent burst at M. The silent burst at X identifies its payer to X, but transmits no page. Any earlier burst at A was outgoing, so A gets the same first credit from X and can stamp only that credit. The inactive intermediate station has no path to W by this cut. M's mask before that marked payment is fixed. Its credit on receiving the payment is 2 if the burst came from this arm's first relay and 1 otherwise. All creation and copying choices depend on masks and page availability, never on the numeric stamp. Only a retained original from M can bring this distinction to W.

Let \(p_a\) be the probability W retains M's original on arm \(a\). Its presence is independent of the input. Without it the best input success is 1/3. With it, its writer identifies the arm and its credit tests one label, giving success 2/3. Hence \(S_I=(1+(p_0+p_1)/2)/3\). Each writer can occur only on its own arm. Guess that arm when its writer appears and the other one otherwise. Using the better of these two rules gives \(S_A\ge(1+\max(p_0,p_1))/2\). This proves the bound. Both the silent preparation and the relay above attain it, as does any independent mixture of the two.

More precisely, let \(Q_a(z)\) be the probability on arm \(a\) of seeing record \(z\) with neither intermediate writer. Keep the missing probability mass out of this sum. On these records even the best arm decision misses with total probability \(\tfrac12\sum_z\min(Q_0(z),Q_1(z))\). On the remaining records the arm is known. Substitution gives the exact gap \(2S_A/3-S_I=\sum_z|Q_0(z)-Q_1(z)|/6\). This uses the receipt history and the copying rule for arbitrary fixed masks. The native trials test the listed settings.

The actual page gives **zero of six** different-input, opposite-arm overlaps for the [side-information inequality](../../../../charge/loop/readback/SIDE.md). Keeping only the displayed credit gives four of six. Physically restricting the channel to that number would need its own calibration. This is a classical clock report. A transported polarization still requires an independent response on the same flight.

Run `python3 -IBS read.py` and `python3 -IB deliver.py` in this directory.
