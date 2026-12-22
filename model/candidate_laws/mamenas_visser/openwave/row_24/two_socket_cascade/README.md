# Two independently addressed neutral sockets on the original release

The original middle-tag release cannot occupy both sockets on the enrolled conserving service. A prepared upper-tag launch does so through two successive transitions on the same apparatus. The original L12 and L13 selector and circular carrier reach their own retained contacts with zero signed link crossings. Replacing the selector by the independently marked X standard gives the corresponding signed unit on one half of starts and reverses that unit under reversed booking. [Design](DESIGN.md) · [Complete record words and count banks](records.json.gz)

## What the observers compare

Two calibrated observers give the original resonant vertex separate memory for visits to sockets A and B. Each visit records its tag and mode and keeps the other socket's reading. The offered schedule is A, B, A, B or its reversal. The first refusal closes further visits. The two outgoing modes reach near and far collectors through the actual level-202 guide words at sweeps 2 and 1,000. The guide clocks use the independently qualified one- and three-contact paths. After the last offer the two input occupations are read separately, and successful collectors resolve their mode before the heat records are combined. Unmoved modes remain in separate residue records. This two-socket instrument extends the [original one-socket service](../../row_09/recapture/README.md) with a supplied second bath address. It also uses the measured [guide instruments](../individual_outlet_aperture/README.md) and the [original selector and carrier bookings](../selector_coherence/README.md).

At 192 exposures on L13, the original middle launch gives one guided product together with both selector and carrier arrivals on approximately **7.114%** of all starts. Two guided products have probability zero. With the upper tag and the same two sockets, the two guided outputs occur on approximately **2.535%** of all starts. They occur with both selector and carrier arrivals on approximately **0.6337%**. The two occupied slots in that cascade carry the separately resolved lines 0.638013865168 and 0.040189943174 in the L13 chart units. The L12 comparison and reversed visit order reproduce the distinction. The cold arm, closed second socket and unaugmented frequency grid give zero two-output events. The upper cascade is also resolved at exposures 96, 384 and 768. The probabilities come from the finite outcome law. Each setting also has two independent seeded draws of 8,388,608 launches.

## The finite exclusion

The booked middle channel starts with an empty pair of sockets. Counting both socket labels separately, the entire connected record graph has three vertices. These are the middle tag with both sockets vacant and the low tag with the original positive line in exactly one socket. A low-tag branch can return that line at its own socket, raising the tag and emptying the socket again. Arbitrary repetitions of these visits conserve one gap unit, with the calibrated middle tag counted as one and the low tag as zero. Because each guide's count is bounded by its socket's occupation, observers cannot receive two occupied modes on this source graph at any finite depth. The upper graph has seven vertices and contains both occupied placements. The upper cascade resolves two frequencies before heating and supplies a same-instrument sensitivity test for the occupation premise. [Finite booking and energy implications](SocketBudget.lean) · [Independent record decoder](verify.py)

OW-24 remains Partial. The original lowest-tag selector and circular stock are in the clear sector under the calibrated link reader. The test establishes the single-quantum budget on the specified conserving graph, including the supplied two-socket extension. An actual source-native second bath address, individually calibrated product charges, and an identified charged daughter are open premises for physical muon decay.

From the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_24.two_socket_cascade
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/row_24/two_socket_cascade/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_24/two_socket_cascade/SocketBudget.lean)
~~~
