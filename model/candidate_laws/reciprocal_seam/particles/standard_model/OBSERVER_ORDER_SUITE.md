# Change the measurement order, or change who reads the record first?

On one prepared two-mode pointer, swapping the first two physical instruments changes a third, independently booked detector's + click rate from **73.99% to 50.02%**. When we hold the physical sequence fixed and change only how observers receive and read its completed facts, **all 1,152 delivery permutations** agree. These are different operations, and the physical time labels are retained in every replay. [Count receipts and finite checks](observer-order-suite.json) · [Executable](observer_order_suite.py)

## What observers record

Prepare the + position mode. Book head A to measure position along \(Z\), head B to measure the tilted axis \(N=(3X+4Z)/5\), and a held head W to read the + or − outcome of an \(X\) recombination. The assignment to A then B or B then A is independent of the pointer preparation. W always goes last, and no outcome changes the choice of the next head. The comparison uses **all starts**, without conditioning on an A or B outcome. The final detector was not used to choose or fit either head.

Each head writes a separate binary pointer. The exact branch probability is the squared norm of the ordered Lüders operators applied to the initial mode. An independent implementation dilates each head to a unitary with a separate pointer qubit, retains all three pointer registers until the terminal comparisons, and agrees with the rational probability of every record string. Neither implementation assumes that the acquisition operators commute.

| First-two-head menu | A then B, held + clicks | B then A, held + clicks | Difference and simultaneous 99% interval |
|---|---:|---:|---:|
| Sharp position and tilted heads | 3,101,366 / 4,191,684 (73.989%) | 2,099,014 / 4,196,324 (50.020%) | 23.968 percentage points [23.784, 24.152] |
| Same axes, unsharp strength \(3/5\) | 2,299,609 / 4,194,184 (54.829%) | 2,258,268 / 4,195,092 (53.831%) | 0.997 percentage points [0.813, 1.181] |
| Both sharp heads on \(Z\) | 2,095,984 / 4,194,825 (49.966%) | 2,096,540 / 4,193,715 (49.992%) | −0.026 percentage points [−0.210, 0.157] |

Under the calibrated instrument, ignoring the first two outcomes shrinks a Bloch vector perpendicular to a head's axis by \(\lambda=\sqrt{1-\eta^2}\). The sharp \(N\) head following \(Z\) leaves an \(X\) component \(12/25\). Putting sharp \(Z\) last erases that component. W therefore predicts \(37/50\) and \(1/2\) respectively. For the weaker heads the exact rates are \(137/250\) and \(673/1250\). Choosing the same axis for both heads removes the order effect. These are detected differences in a common readout, not an artefact of different event labels or selection of first clicks.

## How receipt availability changes a prediction

An observer who knows the sharp A-then-B booking and received only A's + result can predict W's + probability as \(37/50\). An observer also given B's + receipt predicts \(4/5\), and B's − receipt changes that forecast to \(1/5\). In the reverse physical order either B receipt still forecasts \(1/2\) at W. These conditional predictions use only the received A and B bits, then check against the held W counts on the corresponding starts. Once the W bit arrives, there is a recorded outcome to compare instead of another prediction.

## What commutes

A trial's setting and its three outcome labels are immutable facts with their actual physical sequence attached. Compare two partial inventories by set union. The resulting seal is defined only after all required facts arrive. Duplicate copies add nothing. The comparison flags conflicting copies rather than accepting whichever arrives last.

For all **48** setting and outcome assignments, verify all **24** delivery permutations with duplicate deliveries, alternating the two observers' inboxes. All **1,152** completed deliveries produce the same seal in either merge order. None of **3,456** incomplete prefixes is called consensus. Reading the three sealed outcomes in all six orders gives **288** agreeing rereads. The merged history always retains its original A-then-B or B-then-A sequence. The replay proves an order-independent merge for this finite declared record interface, not the confluence of arbitrary native repair events.

This is a commissioned finite Hilbert-space detector model with simulated acquisitions. It neither locates the two modes in an emergent bulk nor claims that the native v3 journal supplies these instrument couplings. The contrast to preserve is between acting on an excitation and comparing a fact an observer already recorded.

Replay from RER:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.observer_order_suite --verify
~~~
