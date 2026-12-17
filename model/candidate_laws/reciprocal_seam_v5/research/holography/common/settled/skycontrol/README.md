# One live return gives the same entropy slope

**2a · Observation.** Receiver R (1600534550) can receive the same five
answers as [the two-bank comparison](../sky/report.py) from one live
[echo](../echoport/README.md). No frozen copy or independent choice of
bank is needed. The reference **value** still fixes an analyzer. This is
a prepared follow-up on the same Level 202 opening, with sharp reads after
the echo. The [receipt](result.json) gives the manifest and probabilities.

## A local implementation

1. Use the [receiver preparation](../sky/report.py) before the live
   read. It leaves R vacant and U (1600534729) holding a neutral with
   field −1 from U to R. Its success probability is 0.999583115465844,
   independent of the live message. A missed exchange leaves that
   step's input unchanged for retry. All uses below start ready. A
   single attempt including a distinguished failure multiplies the
   entropy slope by that readiness probability.
2. The six seats in order are D B A C H J as in [the survey](../sky/sky.py).
   Inspect the two AC loads after the echo permutation. Interchange DB
   with AC by BA DB AC BA, each pair two unmarked visits. Inspect AC
   again. An occupied seat at this second check is a hit. Its position
   is the letter. Interchange back only on a hit. On a missed outside
   launch, the first AC total is the letter. On a BD primary the
   earlier public flag is known to AC. Read the letter by interchanging
   AC with HJ by CH AC HJ CH, inspecting AC and undoing this interchange.
   Thus **A and C are vacant in every case**. This parking step matters
   because C can contain the signal on an exterior miss.
3. On U C A use digit 0 for UC and 1 for CA, one isolated visit per
   digit. Choose 01011101 on a miss and 01010001 on a hit. Measure
   the final occupation. The chance that **C is vacant** is 23/64 or
   55/64 respectively. Restore the neutral to U by one or two full
   swaps if displaced. A fresh UC turn and a sharp read supply a fair
   second answer. Restore U again. Only the hit controls the word.
   Both letters give the same hit probability, so the two answers are
   jointly uniform on either flag.
4. Send the [same three bits](../sky/report.py) to R, either 000 on
   vacancy or 1 followed by the two answers. R counts the six UR reads
   including resets. All private comparisons occur before this
   transcript. No outside clock or side record is available to R in this
   protocol. The source trigger, controller and isolation are supplied.

[Exact calculation](one.py) doubles the common denominator at each visit
and updates contacted numerators by
$(x+y-i(x-y),x+y+i(x-y))$. The middle-seat occupations are 41/64 and
9/64. Every unmarked word of length at most seven misses both settings
for the stated start and middle-seat detector. At eight visits the
shortest words differ in at least two digits. A single switched visit
suffices at length ten via 0100011010 and 0100010010. A fixed unitary
word with two different sharp starting positions cannot realize both
occupations on this triple. The third probability in that row would
be 14/64. A Gaussian dyadic squared norm cannot contain an odd power of
seven in its numerator, since a sum of two squares divisible by seven
has both squares divisible by 49. Marking each visit of the eight-digit
words gives vacancy 43/64 on **both**, eliminating the response.

[Fixed reference and multiple copies](fixed.md) gives the sharp constraint from the measured reference entropy, and a control that evades it when that entropy changes.

## What the receiver can and cannot infer

Write $t=qr^2$ for the unconditional hit rate. R's single-answer
probability is $h=(23+32t)/64$, with the other four probabilities
$(1-h)/4$. This equals the balanced comparison for **all** $t$ at its
fixed reference $t_0=9/32$. With $H$ binary entropy in nats,
$$
 S_R=H(h)+(1-h)\ln4,\qquad S'_R(t_0)=-\ln2.
$$
The [capacity calculation](../sky/Sky.lean) therefore applies to this
specified register. The four hidden completions are still distinguished
by the upstream pair of answers. If R also knows the original hit, the
derivative of its enlarged entropy plus the same edge term is
$\ln(23/9)+H(55/64)-H(23/64)=0.6913083$ per unit $t$.
The choice of accessible record is consequential.

Among fixed filters of one binary hit with two uniform answers on the
resolved arm, $h$ is affine. The prescribed edge gain
$(h\ln4)'=\ln2$ forces slope 1/2. Stationarity forces $H'(h)=0$,
hence $h(t_0)=1/2$. These uniquely fix both vacancy probabilities.
More generally, a fixed channel acting on the binary hit has outcome
probabilities $p_i=a_i+b_i t$. Its Shannon entropy has second derivative
$-\sum_i b_i^2/p_i$ in the interior, strictly negative for any varying
law. One such reader cannot have a constant nonzero entropy slope on an
interval. Each tangent away from this reference needs separate support.

**2b · Scope.** The six-seat return and the regional answers can be
on one record chain. The X, Y and Z contrasts and the unmarked return
use separate matched copies. The agreement does not identify R or its
ancillary contacts with a surveyed proper rim, nor certify that its
register exhausts the region. A shell-support and proper-volume
calibration remains necessary. One primary record does not contain
the measured family of probabilities.

Replay at the RER root. The test enumerates every reachable terminal
position, compares amplitudes to the registered visits and checks the
disclosure control by differencing the full entropy.

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skycontrol.one
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skycontrol
~~~
