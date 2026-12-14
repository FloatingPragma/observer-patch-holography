# Which histories carry both a clock and the source?

**All six holders can exchange fresh bits repeatedly while the pooled colour preparation stays exactly unchanged.** The test gives tight relative timing on a single history. On one family of inputs those same records also measure the contact score. On the [central variation](../row_26/central_record.md) every delivered bit belongs to a part of the ensemble whose probability and readings are independent of the variation. Pooling the two successful experiments would hide this difference.

[Exact counts](flag_clock.json) · [Calculation](flag_clock.py) · [Independent checks](test_flag_clock.py) · [Earlier two-way comparison](echo_depth.md#two-way-timing-without-identifying-a-flight-time)

## 2a · An actual bit at each confirmed exchange

Use the [six-holder Level 4 guide](../row_26/six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Index 288–291–290–481–483–480 by 0 to 5. One sweep here is B (01, 23, 45) then A (12, 34). Count two continuing records including waits on each holder's own clock. The alignment, long release, projective instruments, bit sources, same-charge replacement and final comparison of logs are supplied for this simulated follow-up. Keep the exterior fixed. These timings assume that each write and read fits the assigned contact window.

1. Each holder records one bit before the first visit and after every visit. Is the colour 3? A no preserves alternatives 1 and 2 coherently. Remember locally whether a yes has ever occurred.
2. At each contact a holder who has previously seen 3 and now sees a no writes a fresh fair random bit as colour 1 or 2. Other holders leave their colour untouched. No setting uses the other holder's result.
3. On a change from 3 to another colour the receiver reads which of 1 and 2 it now has. Later compare the receiver's log with the partner's send log. Keep all attempts and all unmatched events.

On different flags the half exchange gives stay or exchange with probabilities 1/2 each. The alternatives end in orthogonal flag records. On a confirmed exchange the receiver gets the chosen bit with certainty. Reversing the bit reverses its answer and leaves the chance of the exchange unchanged. Removing the exchange eliminates delivery. On equal flags neither flag changes. This holds even with earlier records. It gives a direct causal signal under the stated instruments. It gives no lower bound on the time spent in flight.

## 1 · Why the pooled source survives

Use the exact six-holder preparation from the [central pulse schedule](../row_26/central_record.md). On the 729 words it is

    ρ(t) = I/729 + t D,     D = −J/6 on the six marker words and zero elsewhere.

J reflects the position of one colour 2 among five of colour 1. Take |t|≤1/128. Each visit preserves ρ(t). Let n be the number of 3s, determined by comparing all six flags. The dynamics and instruments conserve n. Its probability is binom(6,n)·2^(6−n)/729.

* At n=0 no holder ever writes or resolves a bit. Every flag test is constant. The full coherence in D survives.
* For n>0, given a pattern of flags, the other sites begin as independent uniform mixtures on 1 and 2. This remains true conditional on the flag history alone. A fresh fair write preserves such a mixture. Two equal flags leave their product unchanged. On unequal flags conditioning on the next flags either keeps or exchanges the two factors. Reading the received colour and pooling its value preserves the mixture. Finally the symmetric random exchanges leave uniform placement at fixed n unchanged.

Thus the input at each stop, averaged over earlier random draws and outcomes, is again ρ(t). This proves equality for any subsequent colour test on that ensemble, including the [one-visit score](../row_26/one_visit.md). Conditioning on a received colour or asking about the cost of the apparatus is a different question.

**Why give the sender memory?** Suppose instead that a single holder, with no prior correlated record, chooses a trace-preserving local channel using a fresh independent message. Require its average E to preserve ρ(t) before propagation at one nonzero t. Then no message changes the outgoing colour ensemble. Indeed the local marginal I/3 forces E to be unital. Reading the other five indices of D as matrix coefficients forces E to fix |1⟩⟨1| and |1⟩⟨2|. Use respectively a mirrored pair avoiding the holder and the pair involving that holder. For Kraus operators K of E, the first equality gives K|1⟩=aₖ|1⟩ with Σ|aₖ|²=1. The second saturates Cauchy–Schwarz against the components ⟨2|K|2⟩, so K|2⟩=aₖ|2⟩. Unitality confines K|3⟩ to colour 3. Take the Kraus list to include every message with its square-root weight. Each message channel separately fixes all operators on 1 and 2 and the projector onto 3. Hence each preserves ρ(t). This obstruction concerns one fresh local write and no side channel. In the protocol above eligibility depends on earlier observed flags.

## 2b · Relative time on the agreed history

Consider 1≤n≤5, which has probability 664/729. One 64-sweep block misses any specified direction on an edge with probability less than .017, even from the worst starting flags. To check this, list the 64 flag patterns. Each sweep has 32 equal-weight choices of stay or exchange on the five contacts. Count equal-flag choices twice. Delete every path containing the designated crossing of unlike flags, propagate the surviving counts for 64 sweeps and divide by 32⁶⁴. The receipt lists the maximum by direction in order n=1,…,5 rounded up in billionths. A second test evolves the individual contacts backwards.

Use three windows of 320 sweeps, starting at 0, 320 and 1049215. If all ten directions have a crossing in the first window, everyone has seen a 3. In each later window every crossing then carries a fresh bit. By the conditional bound in five consecutive blocks and a union bound across three windows and ten directions, the probability of missing this certificate is below 30·.017⁵ < 4.26×10⁻⁸ within these sectors. The overall success probability exceeds .91. The n=0 and n=6 histories never deliver any bit. The calculation counts those failures.

For adjacent stations try a static assignment with positive intervals u,v per sweep in one reconstructed time and arbitrary relative offset e at that contact. Assume an influence from a fresh choice to a receipt stays causal and each local contact window fits within one sweep. A send from the first station at index k requires e+k(v−u)≥−v. The reverse requires e+k(v−u)≤u. Choose the earlier lower and later upper bound when v>u, or the opposite pair when v<u. The indices can differ within a window. Their separation is at least K=2²⁰. Hence

    K |v−u| ≤ u+v,     (K−1)/(K+1) ≤ v/u ≤ (K+1)/(K−1).

This [clock inequality](EchoDepth.lean) now applies on the successful histories simultaneously across the five links. A common origin is unnecessary. A geometric lapse ratio still needs the proper duration per sweep at both stations. The comparison supplies no physical seconds, distances or change in the size of a region.

## 2a and 2b · Compare the source in those same records

First try any mixture of uniform preparations at fixed n. Measure the local flag frequency f and the frequency r of a directed crossing per sweep on one link, including crossings before eligibility. At fixed n these have means n/6 and n(6−n)/60. The probability that two neighbours hold the same colour is

    [2n(n−1)+(6−n)(5−n)]/60.

A diagonal input has odd probability p equal to half the unequal-colour probability. All links give the same mean. The direct score is Q=16p, so for every such mixture

    Q = 4 + 24r − 4f.

These are expectations on the full ensemble, without selecting the most punctual histories. The six initial flags already determine n on one history. Errors at most ε on both frequencies cost at most 28ε on Q. The timing success bound is separate from sampling precision. At n=1 and n=5 both crossing rates are 1/12, yet the scores are 16/3 and 8/3. The extra flag frequency separates them. Changing n also changes the pressure.

**Now keep the pressure fixed by using the central variation.** The entire flag and message log has the same distribution at every t. The unprobed score changes from 16/3 to 16/3+t/3. All of this response comes from n=0, with probability 64/729 and conditional score 4+243t/64. This follows from the marker score difference and the normalization of that sector. Every history carrying a bit has zero sensitivity to t. Conversely the [weak two-way test](echo_depth.md) can signal on the marker sector with controlled disturbance.

The calculation separates timing from source sensitivity on this instrument. For the [conditional exterior prediction](../row_26/six_radii.md#what-gravity-would-predict) the required log lapse slope is 16κ/15 between 291 and 288. An inference using only these flag and bit records cannot recover a nonzero slope. The comparison does not exclude gravitational redshift. Linking a clock to the pressure-matched variation still needs a clock calibration sensitive on the same support or a theorem justifying the comparison across sectors.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.flag_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_flag_clock"
~~~
