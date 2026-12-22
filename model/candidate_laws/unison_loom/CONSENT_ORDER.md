# Does consent provide the missing causal comparisons?

**A scheduled exchange and a detectable change give different
answers.** Loom collects a two-bit decision before each
active write closes. Counting all of these relay paths
makes an expanding chart possible for the order and hand
clock alone. A flat chart works equally well. Counting
only the labels where a single recorded choice can change
a decision leaves a large [clock discrepancy](MOVING_HAND.md).

[Reader](consent_order.py) · [Measured addresses and alternatives](consent_order.json)
· [Independent full replay](test_consent_order.py) · [Plan](SHUTTER_PLAN.md)

## 1 · What information does consent exchange?

Use the same four [320-home histories](manifest.json).
Receivers 0 and 319 can compare every load word, active
flag and sign after settlement. The [repair](law.py) calls
the [consent operation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py#L126). Each
home reports whether it has zero load or double load.
Relay the bitwise union of the local and three neighbouring
reports. After h rounds, induction gives exactly the union
over sites within h hops. The diameter is 23 hops on
each sphere. Every home then sees the same decision.
Code 3 means continue. The final code indicates which
loads remain. Internal rounds have no recorded duration.

The earlier order of [active commitments](MOVING_HAND.md)
conditioned on admission. Its parent lists omit the paths
of these reductions. It is unsafe to call the gaps in this
order physical spacelike separations without checking what
the flag can convey.

## 2a · Which choices can a distant observer distinguish?

At each actual odd total, reverse the winner, holding
other comparison signs fixed. Continue on the stated law
until the changed load disappears, the decision first
differs or the active history ends. The alternative branch
can finish earlier or continue beyond the observed stop.
Only their common prefix through that first different
decision is needed. This is a calculation on legal alternatives
from measured settings. No second flag was observed in
the original experiment.

For example, at label 57 of L2-6093 homes 197 and 199 make
the comparison at seam 278. Reversing it changes the
observed 3 to 1 at that write, including for home 0, at
least 16 graph hops from either end. A separate earlier
choice at seam 383 on write 5 first changes the decision
at 37. A listener can distinguish the two decisions.
The decision alone does not identify the sender.

| Settlement | Odd choices | Changed that write | Changed by stop | Distinct labels of first difference | Longer spans retained |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 3,528 | 5 | 546 | 28 | 202 of 222 |
| L2-7093 | 2,703 | 7 | 822 | 17 | 200 of 203 |
| L2-8093 | 2,817 | 1 | 334 | 10 | 206 of 230 |
| L2-9093 | 2,278 | 1 | 300 | 14 | 201 of 247 |
| Total | 11,326 | 14 | 2,002 | 69 | 809 of 902 |

Compute the immediate flag both by direct union and by
23 relays. Trace delayed changes by the two load differences
until cancellation or the first different flag. A separate
replay carries every changed load vector through another
legal service order and checks every first differing address.
The signal tested here is the decision word. Loop reports,
signs, changed individual sensor readings and intermediate
traffic could distinguish other choices.

## 2b · Two interpretations of the same operation

### Give every sensitive label universal reach

At each label w where **any** alternative first changes
the flag, allow every home at \(w-1\) to reach every home
at w. This deliberately grants more reach than the single
test establishes at those labels. Keep the larger contact
order elsewhere. For each longer hand span \(i,j\) at B
look again for a central k with two versions of margin.
All three labels must lie between the same successive
cuts, since crossing any cut now makes the records comparable.

With immediate changes only, 899 of 902 spans survive.
Their log score against the tighter duration bound is
90.33 with positive phase and 65.78 allowing either
direction. Including delayed changes gives 809 spans,
189 plus signs, and scores 86.54 and 65.22. Use the
same [conditional sign test](MOVING_HAND.md) with the
same calibration, radius convention and limitations.
The wider order **still** needs missing comparisons to
mean spacelike separation for this inference. Multiple
joint changes, physical relay traffic even when flags
agree, and unobserved channels remain possible.

### Give every scheduled exchange universal reach

Suppose each site's completed version precedes that
site's next local input and every relay operation is a
causal channel, even when its value is insensitive to
a particular change. Then every completed version precedes
every version one label later by the consent paths.
Take distinct records at the same label to be incomparable.
This is a proposed order on completed records only. It
asserts neither independent messages from every sender
nor access to the intermediate reports.

**An explicit family of readings.** Give every origin
the frozen L1 period \(\gamma=2\pi\theta/\log 3=3.004549\)
in units of the de Sitter radius R, using direct matching.
Take equal labels at equal proper times for this example.
With \(m_1=1\), set \(m_j=\exp[-\gamma(j-1)]\).
Place distinct comoving sites inside a region of diameter
less than the last conformal gap \(m_{T-1}-m_T\).
For example use half that gap and equally spaced sites.
All pairs with increasing labels are timelike. Equal labels
at distinct sites are spacelike. Each observer can translate
its own origin to the centre. Every fixed separation grows
by \(e^\gamma\) per period in that description.

The same ordering and periods fit flat spacetime with
stationary sites of diameter less than \(\gamma R\).
Both constructions already work on one spatial line.
Three spatial coordinates are also possible. They give
identical calibrated sign probabilities since neither
placement enters the sign analyser. The example concerns
the completed versions and proper periods. It makes no
prediction of measured bearings, wave speeds, dwell times
within a write or force. Equal label times and positions
are supplied.

**A testable cost of the expanding reading.** Keep fixed
comoving positions and the steady period at home 0 only.
Even without synchrony or a known clock at B, the last
two legs \(0_{T-2}\to B_{T-1}\to0_T\) require

\[
 \frac{D_{0B}(1)}R = r
 \ \le\ \frac{m_{T-2}-m_T}{2}
 =\tfrac12 e^{-\gamma(T-3)}(1-e^{-2\gamma}).
\]

Here D is the model's proper separation at the epoch of
0's first record, m is normalized there and the two
conformal legs must each cover at least r. An independently
calibrated lower bound on a single early separation above
the stated value would exclude this comoving reading.

| Settlement | T | Example diameter in initial radius units | Upper bound on initial separation from 0, rounded up |
|---|---:|---:|---:|
| L2-6093 | 165 | \(9.66\,10^{-214}\) | \(2.046\,10^{-212}\) |
| L2-7093 | 87 | \(5.81\,10^{-112}\) | \(1.230\,10^{-110}\) |
| L2-8093 | 66 | \(1.47\,10^{-84}\) | \(3.104\,10^{-83}\) |
| L2-9093 | 44 | \(7.46\,10^{-56}\) | \(1.581\,10^{-54}\) |

The numbers use the point calibration and depend exponentially
on the period. The formula gives the dependence on any
other assumed rate. These are conditional upper limits.
No measurement of such a tiny distance, gravitational
coupling or physical expansion has been made. A range
measurement needs an identified return with a bounded
turnaround and an independently calibrated signal speed.
The number of relays alone supplies neither.
