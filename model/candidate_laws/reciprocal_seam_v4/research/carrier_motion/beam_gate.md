# Two received tags and a timed reply at P

**2a · A recorded signal.** T sends two tagged flux impulses. P records their electric responses. On a matched copy P challenges K and records K's reply. Every attempt counts, including a failed tag or an incorrect sign. The first response from K moves by one full P write when K changes the replying port. Both paths have the same sender, recipient, preparation and service order. J independently checks the direct time. The [earlier phase shifts](beam_radar.md) from scattering enter a different comparison.

**2b · A comparison of clocks.** On each of nine source preparations for each active contact, the ratio of P's half-trip to the interval between the two arrivals is 1 for the direct response and 3/2 for the later one, within .0004 on the clock calibration. This resolves a propagation delay even on the charge histories that change the phase. Converting either response into a proper distance requires selecting a light path and calibrating the instrument. A [round rim](../../openwave/row_26/gate_ratio.md) and its angular survey remain open.

[Trial counts and clock readings](beam_gate_returns.json) · [Reader](beam_gate.py) · [Ratios and gate counts](beam_gate.json) · [Independent checks](test_beam_gate.py) · [Lean identities](BeamGate.lean)

## Histories, instruments and clocks

Use release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The archive supplies the [contacts](phase_chart.json). The detector trials are simulated follow-ups, seed 20261216283. There is no substrate persistence test.

Use the [same transferred GHI preparations](beam_radar.md#the-preparations-and-clocks) with vacancy V and held guards. Test the selected, remaining and blank groups, the two hidden signs and both signs of the binary and ternary drives averaged within permutation sectors. After seven native contacts allow HG on the second field write. After eight allow VH. Hold on all other field writes. These are distinct histories with the supplied [split action](../../openwave/joint_field/ACTION.md) and branch-independent coherent field fluctuations. The original exterior is absent.

| Observer | Address | Role |
|---|---:|---|
| P | 1549354416 | Launch on \(w=PW\), read the same port |
| T | 1549365880 | Send two tags on \(TX\) |
| K | 1549354419 | Read \(k=IK+JK\), answer on \(k\) or \(i=IK\) |
| J | 1549354417 | Read and answer on \(j=JK\) |

P and T use the [bridge clock protocol](clock_triangle.md). P's 1549354378–1549354425 bridge uses the positive already balancing the guard at 1549354381. T uses 1549365875–1549365874, balanced by a lower at 1549365873 and held positives at 1549365850 and 1549365884. The extra gradient has zero curl. Both darts of each bridge are on one traced face, giving an independent clock. Read occupancies through booked transfers after freezing. The tests check the paths and inverse through all 108 vacancy and colour words. Take clock marks on matched copies. A fixed relation of one passive advance per completed field operation, repeated appointments and the short unwrapped phase branch are calibration assumptions. Neither observer receives a common time origin.

For four phase scans use \(Z=(p_0-p_2+i(p_3-p_1))/4\). Divide \(-\arg(Z_2/Z_1)\) by the measured log population ratio of the dephased reference to obtain an elapsed modular interval. Each probability uses \(2^{48}\) repetitions with the [earlier allowance](joint_plan.py) of \(2.5\,10^{-7}\). One advance lies in [.0084267,.0084294] on either clock. T's emission interval and P's received interval agree within .0004 in ratio on the ordinary arms. On P alone the population ratio cancels. P also compares its first and second waits separately.

## Four trials per repetition

The signs are fair, independent and matched only when the answers are compared. A pulse of signed amplitude \(a\) on link combination \(x\) translates flux by \(9h a C^\top x\). A detector adds an independent Gaussian pointer of position width 2 to its electric reading. Include its conjugate kick as described below. The large displacements, repeated detector and immediate service between operations are supplied apparatus. One trial on each of four independent copies makes a repetition.

1. T sends signs of amplitudes 48 and 144 before successive field writes. P records a quiet opening below 24 in magnitude, a first signed reading between 24 and 72 and a second signed reading at least 72. Require both signs correct.
2. P sends a sign of amplitude 48. K reads \(E_k-2\) after one write. Above 24 in magnitude K returns its decoded sign times a private sign at amplitude 288 on \(k\). Otherwise it stays silent. P records a quiet opening and first reading, both below 144 in magnitude. At write two P checks the product of the original and private signs against a reading at least 144 in the required direction.
3. Repeat at J, reading \(E_j-1\) and answering on \(j\) with the same settings. This tests a second observer without refitting the threshold.
4. K uses its original detector and answers on \(i\) alone. The first nonzero transfer is \(1/72\) in the pilot units, so multiply the reply strength by 72. P checks writes two and three, accepting the first matching answer. This large gain is deliberate. The response time follows from a zero in the earlier transfer and is independent of this gain.

All trials use the same local apertures. Clock phases are read on separate repeated copies at each aperture. A successful gate needs the two tags, correct decoding at the respondent and a matching answer by the deadline. The denominator includes all 32,768 repetitions. For the tag record or for a reply at write \(n\), P uses its own marks \(s_1,s_2\) or \(t_0,t_n\) respectively. The gate asks
\[
 \frac{t_n-t_0}{2(s_2-s_1)}\le\lambda .
\]
No earlier home threshold crossing occurred in the replies. The log retains a flag for such a crossing. If one occurs, the reader rejects that file for finer timing. No message is accepted solely because a detector fired.

## Why the first timing is independent of the moving charge

For incidence \(C\) and area diagonal \(A\) set \(M=h^2 C A^{-1} C^\top\). The first two signed pulse coefficients are \(9M,9(2M-M^2)\) on held steps. Write \(m=HG\) or \(VH\). The active interval adds a terminal electric increment \(mQ\) and an integrated contribution \(-MmJ\), where \(J\) integrates the exchange-induced occupancy change. These are operator identities from the two shears. Their contribution to \(E_w\) on that interval vanishes since \(w^\top m=w^\top M m=0\). This leaves the entire pointer distribution through write two unaffected by activating the contact. Earlier native histories can still change the incoming fields.

The first coefficient from TX to \(w\), from \(w\) to either \(k,j\), and back from either of them equals one. From \(i\) to \(w\) it vanishes. In \(C^\top C A^{-1} C^\top i\) the entries on faces 2 and 0 are \(-1,-7/8\). The second coefficient is therefore \(1/72\). The relay's flux displacement at write one leaves the electric coordinate governing the next exchange unchanged. Its sign cannot change the transfer on that contact. At write three the sole extra term at P is
\[
 (M^2)_{wm} J,\qquad
 (M^2)_{wm}=-1/648\ \text{on HG},\quad +1/162\ \text{on VH}.
\]
Each instantaneous occupancy and its initial value are projections, so \(\|J\|\le1\). Thus the first responding write follows from the propagation coefficients even with an unknown current, before any choice of the threshold.

## How the count errors are controlled

For a port \(y\) use the pointer coupling \(\exp(-iE_y p)\) with \([q,p]=i\), widths \(2,1/4\) and zero symmetrized covariance. It moves \(q\) by \(E_y\) and the flux by \(-18 C^\top y p\). The two earlier pointer outputs and the final one commute as stored readings. Before applying the relay rule the held linear Gaussian circuit gives their joint distribution. The code adds the known displacement on each decoded branch. The charge dependence on this circuit is a mixture over the four incoming vacancy positions because the readouts are diagonal in these alternatives. No vacancy is inspected. The independent calculation uses the impulse polynomials through degree three and recovers every response and every pointer covariance to \(10^{-12}\).

The final sample on \(i\) alone uses the held continuation to generate its counts. Here is a bound on that substitution for the active trial. On the branch with correct decoding, fix the signs and force the corresponding reply for the calculation. All earlier recorded events are common to the active and held descriptions. The signed home readouts \(A',B'\) including pointer noise on the two circuits differ in operator norm by at most \(1/162\). The operators need not commute.

For \(P_-=1_{A'\le c}\), \(Q_+=1_{B'\ge c+s}\), \(s>0\), one has \(\|P_-Q_+\|\le\|A'-B'\|/s\). Integrate the derivative of \(P_- e^{tA'}e^{-tB'} Q_+\) from zero to infinity. The norm of the derivative is bounded by \(e^{-ts}\|A'-B'\|\). For a normalized vector split into the two \(B'\) spectral parts. Its norm on the wrong side of the active threshold is bounded by the held error amplitude with threshold shifted by \(s\), plus \(1/(162s)\). Mixtures obey the same bound on probability after squaring. Earlier successful records only restrict this error event on the forced branch.

At \(c=144\) the held mean clears the threshold by at least \(144-48(37/36)-.024\). The variance is below 54.897. Taking \(s=32\) gives an active wrong-decision probability below \(4\,10^{-8}\). The same argument applies to the silent and wrong-sign branches by reversing the inequalities. The [interval checks](test_beam_gate.py) also bound the probability of missing the tag pair by .000953, decoding the challenge incorrectly by \(4\,10^{-13}\), an early home trigger by \(2\,10^{-31}\), and a direct miss or premature \(i\) success by .0000142. These are bounds on the stipulated detector, uniform over the source mixtures. By the union bound the correct gate pattern on either ordinary route has probability above .99903. The measured fractions are finite samples. A simultaneous allowance .018 for the 336 gate frequencies costs less than \(10^{-6}\) by Hoeffding and a union bound. Add the last-bin bound for the active \(i\) result and treat the clock calibration separately.

## Results and limits

Across the 18 ordinary settings the counts are as follows. The ratio is the time of the first nonzero response divided by twice the received tag spacing.

| Reply | Ratio | By 3/4 | By 5/4 | By 7/4 |
|---|---:|---:|---:|---:|
| K on \(k\) | 1 | 0 | 32724–32748 | 32724–32748 |
| J on \(j\) | 1 | 0 | 32724–32747 | 32724–32747 |
| K on \(i\) | 3/2 | 0 | 0–2 | 32724–32748 |

* Removing the second tag leaves 28 accepted repetitions per final gate. Muting the relay leaves at most one. Independent random replies give fractions .494–.504.
* Doubling every P clock advance doubles the received-to-sent interval ratio while preserving both home gate ratios. Doubling only the first P wait shifts the ratios to \(3/2,2\). The intermediate mark reveals the unequal waits. A changed first wait alone can therefore imitate the change of reply port on one raw comparison.
* The difference between \(k\) and \(i\) survives on the same source and endpoints. A direct and universal optical time for these endpoints cannot be identified with both readings under a common port delay correction. Port-dependent delays and a separately calibrated direct ray remain possible. The clock marks resolve the operation slots. Sub-write delays require an independent optical calibration.

This is a finite test of the [gate comparison](../../openwave/row_26/gate_ratio.md). There is no calibrated physical rim, relation to the weighed pulse or continuum of nearby chords. With this fixed list of positive slots, the success fraction is zero below the first slot. It cannot supply the [short-time coefficient](../../openwave/row_26/shell_cone.md) or test the [oblique angle and flight](../../openwave/row_27/cone_ray.md). The same-source comparison still needed is a registered direct respondent at independently known shrinking separations, with controlled latency, proper clock resolution and a physical match to the stress and volume survey.

## Replay from the research checkout

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/beam_gate_returns.py --rer . --verify
.venv/bin/python -B -m "$m.beam_gate" | cmp - "$k/beam_gate.json"
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$k/test_beam_gate.py"
(cd Lean && lake env lean "../$k/BeamGate.lean")
~~~
