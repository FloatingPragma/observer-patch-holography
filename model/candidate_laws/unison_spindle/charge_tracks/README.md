# Can the receivers read a charge twice on the same path?

**Homes 0 and 319 can read the sign of a moving
charge from two electric measurements.** With every load
sign hidden, the measurements give eight negative and three
positive answers on a fresh panel. All eleven agree with
the sealed transactions. Only 33 of the 3,247 paths met the
resolution requirement. On 22 of those the receivers give
no answer.

The transported clock predicts the arriving hand signs
better than the receiving home's wait on these eleven paths
together. Nine end in cancellation and two at a meeting.
This gives no persistent particle identity beyond the contact,
proper duration or rest mass. Spindle is the reference law
and Loom is the matched control. The final law has not been found.

[Plan](DESIGN.md) · [Both decisions on the new panel](blind.json)
· [What unsigned records determine](Unsigned.lean) · [Replay](#replay)

## 1 · What is being followed?

Use the [Collider cohort and stopping rule](https://github.com/muellerberndt/large-defect-collider/blob/2e4aca55f721b4684cfa2fa7ae160d0feff015e3/PAIRS.md).
Identify a start by the preparation, close 5 and home.
Use every vacancy and every double there. A preparation
ending before close 5 supplies no start. Follow exchanges
with unit loads using the ordered contacts of each write.
At a meeting of like charges either continuation could carry
the tag. Stop there even on a contact with no exchange.
Record opposite-charge cancellation separately. A surviving
tag at settlement is censored.

Homes 0 and 319 each receive these readings at settlement.
Verify both deliveries. Count their common electric readings
once. Spindle and Loom share the transactions and electric
readings. Their hands give separate signs. The records permit
a retrospective comparison of paths. They supply no physical
length or travel time for a contact.

## 2a · What the two electric channels measure

Use close 5 through the close before the terminal report.
With \(n\) included closes, take the first \(\lfloor n/2\rfloor\)
and the remaining closes as separate windows. Home 0 takes
the electric closings. Home 319 takes the **next** opening
means. Either receiver could recover both from the shared
record. Under the [meter calibration](../../unison_loom/BALANCE.md)
the two channels have independent errors of variance three,
conditional on the transactions and opening differences.

Write \(D\) for outward sums on the 320 homes. Choose columns
\(H\) on homes so \(W=D^\top H\) has orthonormal columns on
the 480 contacts. By the electric balance, circulation
contributes zero to the projected change since \(DB=0\).
The mean change in a projected electric level equals the
change of the measured load map projected on \(H\).

* **Eight components.** Take the first eight nonconstant
  modes of the corner graph with mass equal to degree divided
  by six. Average over each home's three corners. Orthonormalize
  the resulting contact differences. This reproduces the
  original two bands up to a change of basis.
* **Complete longitudinal measurement.** Remove one redundant
  home row from \(D\). Whiten the other rows by the inverse
  Cholesky factor of their Gram matrix. This spans all 319
  independent differences, including the first eight. There
  is no proposed continuum propagation law for the additional
  components.

For each window let \(X_t=H_{i(t)}\) at the recorded site.
Set the charge contrast at that site to **zero** and project
the other load contrasts on \(H\) to obtain \(Z_t\). The fit
receives the path and the other loads. It never uses the
candidate sign to construct a background or select a gain.
The proposed path itself comes from transactions that
include load information. This is a separate electric check
of a proposed sign.

Subtract temporal means in each column. Remove the component
of \(X\) parallel to \(Z\) in the joint space of times and
columns, skipping this removal for zero background. Denote
the result by \(x\). Fit each projected meter \(Y\) with
its own offset vector and background gain. The coefficient
and its standard error are

\[
 \widehat q=\langle x,Y\rangle/\|x\|^2,\qquad
 \sigma=\sqrt3/\|x\|.
\]

Squared norms below \(10^{-16}\) count as zero. Keep a
missing estimate when \(x\) vanishes. An independent
[calculation](audit.py) solves for the minimum norm contact
flow of the centred moving unit source. It uses
\((DD^\top)^+\) on the zero-sum subspace. Removing the
background there gives the same answer because the squared
flow norm of a source \(v\) is \(v^\top(DD^\top)^+v\).

### Why the additional components can help

The full contact space of differences is the orthogonal sum
of the original eight and a complement. For any one
background gain \(b\), the full squared norm of \(X-bZ\)
is the sum of the two squared norms. Each term uses its own
temporal centring. Minimizing over \(b\) leaves at least
the minimum of the first term alone. The extra readings
therefore cannot increase the model standard error. They
can change the estimate in either direction. A single
background gain across components, a common charge response,
the noise law and correct matching are essential here.

### Two distinct decisions

For a proposed sign \(s\) require both log advantages
\((s\widehat q-1/2)/\sigma^2\) and \(2s\widehat q/\sigma^2\)
to reach \(\log 20\) on **each** channel in the full interval
and in each half. This is the original descriptive test.

For the additional check, test whether the average of the
two channel means has the proposed sign in each half.
Use \(z=s(\widehat q_0+\widehat q_{319})/(\sqrt2\sigma)\).
If the mean has zero or opposite sign in at least one half,
the larger of the two one-sided normal tail probabilities
is at least the tail for a true null. Thus that maximum
is a valid test probability. Multiplying it by the number
of measurable track and detector pairs controls the family
by addition, even with shared contacts. Require this product
to be at most 0.001 **and** the six descriptive passes.
The extra check concerns the sign of a mean. It does not
establish an exact magnitude of one, or a separately
significant signal on every single meter.

## 2b · What the hand can add

On the paths selected by the complete electric reading,
keep readouts at a different final home from the opening
home through report 52. Exclude a report containing a
meeting or cancellation. Include a last move at settlement
if the sign survives. Check the source, destination, charge
and number of exchanges against the permutation of the
hands. Several exchanges on one report give one final sign.

Withhold the signs. Use the [two angles learned on unit loads](../registration/BLIND.md)
on each law. Compare the incoming hand's own count since
reset with the receiving home's wait since its own reset.
As in the [arrival test](../CLOCK_TRIAL.md), distribute
the rival total equally over the actual free operations.
A tie contributes zero. Otherwise sum the log probability
ratio of the recorded answers, increasing the rival answer
probability by \(10^{-7}\) up to one for numerical tolerance.

Conditional on the settings and electric selection, the
independent sign model gives mean likelihood ratio at most
one under the rival. For two laws, two electric selections
and three charge groups the common log cutoff is
\(\log(12/0.001)\), about 9.393. This spends 0.001 per panel
on the clock comparisons. The full cohort scores serve as
controls. The test compares these two specified clocks.
The phase does not continue coherently after a reset.

## How much changes on the original records?

[The twelve pairs](original.json) contain 405 starts,
341 with at least one move. Of the 405, 246 end in a
meeting, 158 in cancellation and one at settlement.
Of 294 full estimates, the original eight components
give one passing track, the complete reading ten. Of
184 paths with estimates on both halves, only the complete
reading has a repeat.

On L2-111093 the vacancy at home 31 moves 109 times before
a like-charge meeting on report 75. Both meters read a
negative signal along the proposed path. Errors in the
table are one conditional standard deviation per meter.

| Window | Eight, closing and opening | Error | Complete, closing and opening | Error |
| --- | ---: | ---: | ---: | ---: |
| Full | −1.43, −0.98 | 0.456 | −1.36, −0.92 | 0.240 |
| First | −1.71, −1.49 | 0.651 | −1.41, −0.87 | 0.347 |
| Second | −1.39, −0.76 | 0.811 | −1.35, −1.06 | 0.362 |

The complete reading gives 0.000654 after allowing for
368 comparisons. This case informed the choice of detector.
Its 42 hand arrivals include 32 distinct waits. The two
log scores, 5.22 on Spindle and 5.54 on Loom, leave the
clocks tied at the stated threshold.

## Do the earlier findings repeat?

Here a full pass needs both channels. A repeat also needs
all four half readings. The last column adds the simultaneous
check for the sign of the paired mean. A preparation is a
pair of Collider runs. Each starting home is a separate path.

| Pairs | Components | Paths | Full estimates | Full passes | Both halves measured | Repeats | Confirmed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 8 | 405 | 294 | 1 | 184 | 0 | 0 |
| 12 | 319 | 405 | 294 | 10 | 184 | 1 | 1 |
| 576 | 8 | 18851 | 13617 | 37 | 8205 | 3 | 1 |
| 576 | 319 | 18851 | 13617 | 407 | 8205 | 40 | 13 |
| 64 | 8 | 2072 | 1546 | 3 | 889 | 0 | 0 |
| 64 | 319 | 2072 | 1546 | 44 | 889 | 2 | 0 |
| 96 | 8 | 3247 | 2320 | 12 | 1393 | 0 | 0 |
| 96 | 319 | 3247 | 2320 | 82 | 1393 | 13 | 6 |

The [576 earlier preparations](archive.json) were used
in other clock experiments. The 13 complete readings
surviving the additional check include six vacancies and
seven doubles. Three end in a meeting, eight in cancellation
and two are censored. Of 518 hand arrivals, 431 distinguish
the waits. The log scores are 68.65 on Spindle and 60.97 on
Loom. Both groups separately pass the clock threshold on
each law.

On the [first fresh panel](repeat.json), both repeats are
doubles. They start at 258 on L2-1236093 and 311 on
L2-1260093. Both end in cancellation. The corrected products
are 0.00834 and 0.00484, above the 0.001 limit. The earlier
test therefore gives **zero** confirmed repeats here.
The two descriptive repeats together have 86 hand arrivals,
71 with different waits. The log scores are 16.65 and 10.26.
There is no hand test on the empty confirmed subset.

## 3 · Can a receiver choose the sign?

For a unit response at error \(\sigma\), either channel
clears both original thresholds in the correct direction
with probability
\[
  \Phi(1/(2\sigma)-\sigma\log 20).
\]
The two channels in each half have independent errors, as
do the two halves. Multiplying those four probabilities
bounds the chance of a correct repeat from above. The
full interval reuses those readings. Summing the products
bounds the expected count even when paths overlap.

Keep paths on which all three errors are at most
\(1/\sqrt{2\log 20}\), about 0.409. At this resolution
each probability above is at least one half. Give the
[decision rule](blind.py) the six field estimates and
their errors. Test both signs. The multiplier is now
twice the total number of selected paths across instruments.
Keep both descriptive checks and use 0.001 for the
paired means. For the individual check replace the paired
tail by the worst one-sided tail of the four individual
half readings. For the hands use the primary calls and
group by their predicted direction. With one selection
the log cutoff is \(\log 6000\), about 8.700.

The [diagnostic on 64 starts](diagnostic.json) selects
none on eight components and only 11 of 2,072 starts
on the complete meter. Across all its paths the expected
number of correct repeats under unit response is at most
2.35. Restricting the comparisons to 22 gives two positive
calls in hindsight. Neither passes the individual check.
The original decision on these records stands.

## 4 · Could the other signs give away the answer?

The other loads can carry information about one missing
sign through their sum. The [unsigned reader](unsigned.py)
receives a bit for each holding before and after each
contact. It says only whether the holding differs from one.
A single occupied end can stay or switch. At a meeting
either both bits disappear or both remain. End both
identities there. For subtracting background keep equal
holdings on their respective homes. Exchanging equal
values cannot change this background. Drop both sources
at a cancellation. Each resulting column has a constant
unknown coefficient until it disappears.

Centre \(H\) across homes. Adding a constant to any
column leaves \(D^\top H\) unchanged. At each close
write down the row of this centred \(H\) at each tag,
using zero after cancellation. Subtract temporal means
within the window. Project the proposed column off the
span of **all** other columns. The residual is orthogonal
to every other trajectory for any choice of their signs
or gains. Use the same estimate, error and zero-power
rule as above. The free span includes the single background
used before, so this control cannot improve resolution.
Check that inequality and every individual move against
the signed route. The single-detector control has its own
allowance for both signs. It uses the same preparations
as section 3.

### Why the sign requires another measurement

Complement each load \(a\) to \(2-a\) and reverse every
winner. For an incoming sum \(n\) and winner bit \(b\)
the first home receives
\(\lfloor n/2\rfloor+b(n\bmod 2)\). With \(4-n\) and
\(1-b\) the result is its complement. The second home
also receives the complement. [Lean](Unsigned.lean) checks
the contact cases, the movement rule above and induction
over any finite sequence of home pairs. The two records
agree on every occupancy bit, change of holding and check
of whether both types remain. A reader of these data cannot
be correct on both inputs at an occupied start.

The [unforced preparation](../../unison_loom/law.py)
gives zero and two equal weight. The order uses ballots.
At each contact the two opening errors have the same
independent normal law. Their difference cancels the
electric level. Swapping the errors reverses the winner
with the same probability. Thus under this draw model
and with just these unsigned records, the two signs at
any selected occupied start have equal probability.
The [mirror replay](test_blind.py) also checks every
contact on L2-111093 in a second legal order.

This symmetry concerns the restricted reader. The signed
stop flag, the comparator values, a seed, the initial
inventory and the electric levels are all withheld from
it. A flag that only says whether to continue is allowed.
No pairing of specific pseudorandom seeds is required.
The electric test below supplies additional measurements.

## The independent 96 pairs

First keep the earlier rule on **all** paths. The complete
meter gives 13 repeats, six confirmed after 2,786 comparisons.
Those six give 250 arrivals, 205 with different waits. The
log scores are 29.69 and 39.11. The eight components give
no repeat.

Now withhold the signs and ask the field to choose the
sign and decide whether the readings are decisive.
The [new panel](blind.json) uses 74 comparisons for
the first two rows together and 66 for the control. Missing
includes every path with no estimate in at least one window.
The upper bounds are conditional expectations rounded here.

| Field instrument | Missing | Above error limit | Selected | Correct repeats, expected upper bound among selected | Signs called | Wrong | Pass separately |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Eight | 1854 | 1392 | 1 | 0.430 | 0 | 0 | 0 |
| Complete | 1854 | 1357 | 36 | 12.466 | 11 | 0 | 0 |
| Unsigned control | 1854 | 1360 | 33 | 11.864 | 11 | 0 | 1 |

The complete meter and the unsigned control choose the
same eleven paths on ten preparations. Every move, stopping
report and reason agrees between the two route readers
across the whole panel. Both recover eight negative and
three positive signs. Nine of those paths end in cancellation
and two at meetings. These counts give no estimate of
accuracy on shorter or unresolved paths.

Only the vacancy starting at home 52 on L2-1292093 passes
even the individual check in the unsigned control. Its last
report is 225. In the first half the two readings are
−1.238 and −1.190 with error 0.209 each. In the second
they are −1.102 and −0.785 with error 0.187. The corrected
worst single tail is 0.000888. The complete fit with one
background gain and 74 comparisons gives 0.001014 on that
path, just outside the same limit. The individual result
is sensitive to the comparison family.

### Does the hand keep the traveller's time?

| Field call | Paths | Arrivals | Different waits | Spindle log score | Loom log score |
| --- | ---: | ---: | ---: | ---: | ---: |
| Negative | 8 | 340 | 284 | 45.18 | 56.33 |
| Positive | 3 | 128 | 107 | 8.55 | 19.73 |
| Together | 11 | 468 | 391 | 53.73 | 76.06 |

The combined calls and the negative calls distinguish the
two clocks on each law. **The positive calls alone leave
the two Spindle clocks tied** at 8.700. Keep that failure.
A reset count is still a count. Turning it into physical
elapsed time requires [independent calibration](../reunion_clocks/FIELD.md).
Neither the sign nor this comparison distinguishes an electron
from other carriers of a negative load contrast.

## Replay

The first design is at `6c2264315`. The two-direction
follow-up is at `fe27b9355`. The unsigned control at
`7f1c9c3e4` was added during generation of the 96 pairs,
before examining their field outcomes. These are separate
tests under the stated conditional models. Their error
allowances do not cover the union of panels, methods,
secondary checks or the wider research search.

Use the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
and [environment](../registration/BLIND.md#reproduce).
The [study](study.py) checks the original
[known](../clock_trial_known.json) and
[fresh](../clock_trial_fresh.json) commitments and the
two [preceding panels](../reunion_clocks/FIELD.md#replay).
Recreate those panels in `temp/held` and `temp/again`.
Use new directories for the next two. The [design](DESIGN.md)
gives the seeds. The deposited results bind the manifests
and angle calibration. Check both receivers' deliveries,
the standalone replay and equality of the field files.
Run from the OPH root.

~~~sh
p=model.candidate_laws.unison_spindle.charge_tracks
python -B -m "$p.study" original
python -B -m "$p.study" archive temp/held temp/again --jobs 3
python -B -m "$p.fresh" temp/first "$STANDALONE"
python -B -m "$p.study" repeat temp/first --jobs 3
python -B -m "$p.study" diagnostic temp/first --jobs 3
python -B -m "$p.fresh" temp/next "$STANDALONE" --blind
python -B -m "$p.study" blind temp/next --jobs 3
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/charge_tracks
~~~
