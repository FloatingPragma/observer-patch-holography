# How do the receivers compare one station twice?

In the [experiment](PLAN.md) on Unison Spindle and Unison Loom,
homes 0 and 319 compare the complete active records in their
deliveries. A station supplies two electric readings at a boundary,
one from a closing instrument and one from the following opening.
The instruments can play different roles. One picks a contact.
The other measures the response. The final law has not been found.

## 1 · Substrate

Use a matched pair of full Level 2 settlements per preparation.
The [panel](panel.py) checks the booking and both sets of receipts.
The two laws use the same transfers and field readings. Count them
once. Their hands have different free rotations. Check their
trigger masks and keep the two sets of signs separate.

Select homes in increasing address order. Skip any home that
shares a corner with a home in the sample. This excludes shared
contacts too. At each home compare two intervals starting after
its own first close. Leave one report between them. The intervals
have lengths 4 and 16, or 2 and 8. Repeat each comparison in
the opposite order and with equal lengths at the same total.
An opening after the final close is required. The two designs
need at least 23 or 13 active reports respectively. An ending
before that opening leaves the setting out of that design.

## 2a · Observer measurements

Use the [electric balance](../../unison_loom/BALANCE.md).
At each of the three contacts use the lower address convention.
Let $f_j$ be the signed transfer to that address. Let $o_j$
average the two readings when the contact opens and $c_j$ be
the closing reading. Between local closes $a$ and $b$ form
two readings of the impulse

$$
 X^{(o)}=\sum_{j=a+1}^{b} f_j+o_{a+1}-o_{b+1},\qquad
 X^{(c)}=\sum_{j=a+1}^{b} f_j+c_a-c_b .
$$

Read the two imaginary loop channels at each incident corner.
Let $z$ combine the triplet with weight $2/5$ and the doublet
with weight $-3/5$. Let $C$ have one row per contact and one
column per corner. Each nonzero entry is two divided by the
length of the corner circuit, positive for traversal from the
lower address. Use the same circuit directions as in the
balance. The mean force reading is

$$
 Y=\frac{1}{b-a}\sum_{j=a+1}^{b} C z_j .
$$

The [reader](stations.py) uses the local histories of the
station and its adjacent meters in the received chart. The
forecast of a field from the full chart plays no role in this
part. Under the surface law the changes of electric reading
telescope. The mean of either impulse is the sum of the mean
forces. This gives a specific prediction for a response per
unit mean force, namely $b-a$ in the supplied calibration.

### Independent noise

Condition on the comparator differences and the transactions.
They determine the transfers and the stopping decision.
In the [Collider](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js)
the independent opening errors have variance six. Their mean
has variance three and is independent of the difference under
the Gaussian model. The closing error has variance three. Each
loop channel has error variance three. The two impulse errors
have covariance $6I$ each. The mean force error has covariance

$$
 K/(b-a),\qquad K=(39/25)CC^\top .
$$

The errors on the three instruments are independent. Distinct
stations use distinct corners and contacts. The gap between
intervals keeps every electric endpoint separate. The nominal
risk calculations assume independent draws across preparations.
The same records enter several tests. Their error allowances add
without assuming those tests independent.

### Which contact?

Use one impulse reader for selection. Let $u,v$ be its two
three-component readings. Pick the single contact with greatest
$|u_j v_j|$ and break ties in contact order. A second choice uses
the normalized sum of the two unit directions, first reversing
the second if their dot product is negative. Use the first
contact if either norm vanishes. A control keeps the first
contact for all choices. Use the same axis at both exposures.

Orient the axis separately in each interval to make its
projection on the selection reading nonnegative. At zero keep
the axis unchanged. Project the held impulse and the force on
this oriented axis. Their means can have either sign. Conditional
on selection, the stated noise formulas for the held readings
remain in force. Swapping the two impulse readers gives a
dependent control. Different placements can select different
contacts. The fixed contact avoids this ambiguity.

### The two ways of reading the result

* The [ratio test](EXPOSURE_PLAN.md) uses both lengths in
  the noise of the mean. It tests a common relative calibration
  while allowing an arbitrary overall gain for each pair.
* The [test with counts hidden](CLOCK.md) receives both
  readings in chronological order. It needs only an upper
  bound on the force noise and receives no lengths.

### What the hand can compare

The [hand reader](hands.py) uses the same homes and intervals.
A hand starts at its preparation or reset and ends at the next
active sign. An exchange implies a firing at the end of that
report. Thus a hand can change address on its last report. The
reader follows the [exchange route](../clock_trial.py) to the
sign. Use the initial address for the selection. With report
numbers starting at zero, a sign with write number $w$ ends at
report $w-1$. Its first opening is $w-k$ for a hand of age $k$.
Keep it only when $a<w-k$ and $w-1\leq b$. Count the openings
covered. Boundary crossings can leave gaps.

Use the [earlier calibration](../registration/learned.json)
for the reference probabilities. Spindle has nominal angles
$\pi/6$ and $(3+\sqrt{5})\pi/12$. Loom has zero and $\pi/6$.
For the rival multiply the nominal pair on the longer interval
by $4^{p-1}$, so that total free angle at a home would scale
as the $p$th power of length with the short calibration fixed.
Also test a stopped free rotation on either interval. Keep
the measured port actions and carries throughout. The
[angular calculation](../clock.py) uses opening differences
and transactions from the delivered chart. It is separate
from the local impulse measurement. The [check](audit.py)
transports the hands directly on every sixteenth setting
starting with the first. It also checks the electric endpoints
using the opposite transaction words and a sum of increments.

Given the settings, assume independent Bernoulli signs with
the specified resets and analyser. Under a fixed rival the
product of the reference probabilities of the observed signs
divided by their rival probabilities has expectation at most
one. Add $10^{-9}$ to each rival probability used in the
denominator as a numerical allowance. A log ratio above
$\log(10000)$ rejects that rival at risk 0.0001. A failure to
reject leaves the rival possible. The power grid does not
exclude other angles, including extra turns.

## 2b · Shared geometry

The two receivers can check the same intervals and instruments.
The periods being compared are local reports. Each impulse
uses two boundary readings and a sum of transfers. Each sign
can use a different physical hand. A shared response per report
would fit the surface dynamics. Establishing proper duration
requires a further comparison with an independently calibrated
instrument on the same events.
