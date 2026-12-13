# Weighing the powered source without stretching it

**A finite set of waits makes even a nonlinear momentum test stationary to a known error.** On a new cut, every one of the 56 exit incidences has unchanged measurements at both ends, including their joint free histories. Together these remove the drift and boundary terms of the virial argument on a specified class of local force measurements. The remaining physical question is whether those measurements carry the complete conserved momentum of the source and its supports.

[Transfer](../NOTE.md) · [Clock price](../clock/NOTE.md) · [Exact replay](read.py) · [Exit list and wait tickets](readings.json) · [Independent checks](test_force.py) · [Finite identities](Force.lean) · [Alternative strain test](../strain/NOTE.md)

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are calculated follow-ups on the archived geometry. The receivers are 1360241572, 1360241575 and the participants on the two labelled rims. The [field contact indices](readings.json) use the [archived chart order](../read.py). Use the same six signed deliveries as the [single-sum measurement](../modular/NOTE.md), one per repetition, and the matched blank. Keep the preparations of the material and the stationary gradients equal. The drives have ended. The observers pair each free c2 advance with their own continuing c3 and c6 record. The timing choices below are supplied experimental settings.

A [four-launch comparison](boost/NOTE.md) tests whether the local work could already carry conserved relativistic momentum on fixed face centres.

## A boundary that includes both sides of the shared faces

The earlier [15-owner enclosure](../../NOTE.md) has a single material exit. Its large shared face could still mediate a force. Instead consider the field's own incidence graph, with an electric seam at one end and a magnetic face at the other. The powered displacement has the form
$$
 E=x d,\qquad B=y u,\qquad u=e_0-e_1,\quad d=Cu,\quad C^T d=6u,\quad Au=u .
$$
The face order starts with 77348, 77458, 77339 and 77352. The c2 step changes $x,y$ and preserves those two directions. Enclose the twelve nonzero electric contacts and **all four** faces meeting them. This is the smallest enlargement of the displaced nodes by all their incidence neighbours. Without either of the last two faces a boundary endpoint itself carries a changed electric reading.

There are **56** incidences out of this set, to **52** distinct further electric contacts. Every crossing joins an unchanged face to an unchanged seam. Even the full oriented electric sum at either boundary face has zero displacement, since $(C^T d)_{2,3}=0$. This holds on every ticket and at every subsequent free wait. For a positive control a unit electric displacement on just the first rim changes the two magnetic field readings $B_2,B_3$ by $5/57$ and $1/3$ in one advance. An interior seam of the original source has a mean square change of $6498/5$. A device with access to that seam can distinguish the preparations.

The conclusion is stronger than cancellation of mean currents. Under c4 the linear observables at these endpoints commute with the displacement of the two-dimensional oscillator plane. The whole free evolution preserves the plane and its symplectic complement. Thus products of the endpoint observables at any chosen free waits, or sequential instruments generated entirely by them with initially independent ancillas, give identical probabilities. The same holds for fixed unchanged material labels. Consequently **every** impulse inferred by a fixed reader of these joint exterior records has exactly zero differential mean. That includes a reader using a whole face sum. It excludes an instrument resolving the separate interior summands, a launch log, a support load changed by the delivery, or a new interaction with the oscillator.

This is an enclosure in the measurement algebra. Physical locality of a stress reader on this enclosure needs justification. A material or control interaction bypassing these incidences must be accounted for separately.

## Stationarity on one delivered copy

The original six-ticket mixture preserves all linear and quadratic means. Higher moments need their own check. At consecutive waits the mean fourth power of $X=d^T E/12$ changes by $-4495553216/3645$. The blank terms cancel because its variance and the displacement's second moment are unchanged.

On each repetition, secretly choose **one** delay $j$ from 0 through 252 after the final drive. Make the same choice in distribution on blanks. Compare terminal readings at delay $j$ and at delay $j+1$ on separate repetitions. Do not condition the reading on the delay, sign, launch time or any preparation record. No instrument observes the oscillator during the wait. The stored energy stays 722 in c4 units, or $2166\arccos(2/3)/\sqrt5$ on the additive clock.

Here is a choice requiring no fit. Let $\theta=\arccos(2/3)$ and set $a_0=1,a_1=-1,a_{k+1}=-2a_k-81a_{k-1}$. Then $a_k=9^k\cos(2k\theta)$. Take the coefficient of $z^j$ in $P(z)$ divided by $P(1)$ as the exact delay probability, with
$$
 P(z)=\prod_{k=1}^{126}\left(9^k(1+z^2)-2a_k z\right).
$$
The replay multiplies integers and verifies that **all** probabilities exceed $1/16000$. Each nonzero even harmonic through 252 vanishes by its own factor. Odd harmonics vanish by sign reversal. Thus every fixed polynomial moment through degree 253 is stationary exactly for the rational selector. For example the [eighth-power test](test_force.py) uses the integer electric recurrence alone. The exact selector also uses the **shortest maximum delay** in a particular class. Require integer delays starting at zero, independent of ticket, cancelling every even harmonic from 2 through 252 on each sign pair separately. The 252 complex roots $e^{\pm2ik\theta}$ are distinct. Otherwise $e^{i\theta}$ would be a root of unity and $2\cos\theta=4/3$ a rational algebraic integer. Any delay polynomial satisfying these requirements must therefore have degree at least 252. This minimality does not cover approximate selectors or cancellations between different deliveries.

The supplied 64-bit selector rounds each probability within $2^{-64}$, with exact total one. The next bound covers this rounding for bounded observables.

### How much can any bounded reading change?

On each ticket the c5 oscillator is displaced coherently by mean occupation $K=722/\sqrt5$. Its number probabilities are $p_n=e^{-K}K^n/n!$. The field complement is unchanged. Use the diagonal number mixture as a mathematical comparison. A number gap $k$ gains a phase $e^{ikj\theta}$ under delay $j$. After the exact randomization only even gaps $k\ge254$ can remain. Each upper diagonal has trace norm bounded by the sum of the magnitudes of its entries, and the opposite diagonal contributes the same. The factor one half in trace distance cancels this two. For $t=0.192$, weighted Cauchy–Schwarz gives
$$
 \sum_{n\ge0}\sqrt{p_n p_{n+k}}
 \le e^{-tk}\sqrt{\sum_n p_n e^{-2tn}\sum_n p_n e^{2tn}}
 =\exp[-tk+K(\cosh(2t)-1)] .
$$
Summing the even tail and adding the total variation of rounding gives
$$
 \epsilon\le\frac{\exp[-254t+K(\cosh(2t)-1)]}{1-e^{-2t}}
             +\frac{253}{2\cdot2^{64}} < 6.3\times10^{-11}.
$$
The replay uses rational exponential bounds. There is no occupation cutoff in this estimate. The test independently sums the first 800 number amplitudes and detects a surviving harmonic at 254.

The diagonal comparison is stationary through every wait. Two successive terminal means of a fixed observable of spectral diameter $L$ therefore differ by at most $2\epsilon L$. This applies to any bounded function of any fixed instrument's outcomes. For unbounded momenta use a justified tail bound, the exact polynomial statement or the quadratic reduction below. The clock resolution and sampling error of an actual experiment would be additional errors.

## Consequence for pressure

Use the [finite static virial](../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) in a common weak-field rest frame. For one spatial component let $I_{jf}$ be the differential impulse received by seam $j$ from face $f$, with the opposite impulse at $f$. Include all supporting contacts. If momentum changes equal the summed impulses, then for any fixed positions $r_j,r_f$ the change of the momentum moment is
$$
 D_{n+1}-D_n=\sum_{j,f}(r_j-r_f) I_{jf},
 \qquad D=\sum_a r_a p_a .
$$
This follows by interchanging the two sums, as checked by [moment](Force.lean). It applies in every coordinate and to the sum over the three coordinates. The measured boundary term is zero for the endpoint readers above. With $h=1/3$ in the additive clock convention, if the complete integrated pressure trace $\Pi$ is the internal impulse moment per interval, then
$$
 |\Delta\Pi|\le 3.78\times10^{-10} L + (e_{\rm rim}+e_{\rm balance})/h .
$$
Here $L$ bounds the spectral diameter of the summed $D$. The errors in impulse-moment units cover omitted boundary interactions and violations of momentum balance. For an exactly quadratic $D$ with matched stationary supports there is zero drift even without the new delay distribution. The bound does not require measuring any individual distance to establish **exact** cancellation when the drift and errors vanish.

There is another exact reduction if the [clamped pressure operator](../strain/NOTE.md) is quadratic but the momentum moment is complicated. With the complement and supports held fixed, write the oscillator's two normalized quadratures with vacuum variance one. The two variances on a one-quantum excitation are three. On the original mixture both are $1+2K$. All three comparisons have zero first and symmetrized mixed moments. Consequently for any affine quadratic pressure
$$
 \Delta\Pi_{\rm pump}=K\big(\langle1|\Pi|1\rangle-\langle0|\Pi|0\rangle\big).
$$
[one_quantum](Force.lean) checks the scalar implication. The number references in this identity require **no new experimental preparation** if momentum conservation is an operator identity on the oscillator sector. Its two diagonal matrix elements have zero time difference for every time-independent momentum moment defined there. The boundary acts identically on both references. This forces zero integrated pressure exactly on the original powered mixture. Conservation only on a different prepared ensemble cannot be used in this step.

The result can reject a proposed complete pressure. One of the [strain controls](../strain/NOTE.md) leaves the second electric reading fixed while giving $-4332/5$ pressure units. Under exact local balance the remaining supports would have to supply $+4332/5$, or that control cannot be the complete physical response.

**What remains.** With the complete energy independently identified and the [source budget](../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean) established, the same bound controls the pressure correction to active mass. The experiment discharges the endpoint blindness and stationarity tests on this domain. The [matter conservation premise G3](../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) still requires a physical reciprocal momentum current on this law, including supports, with its boundary forces measured on these records. Neither the scalar energy current nor the c4 charge bracket supplies that identification. Geometry, the normalized field equation and the exterior range observation remain separate. A physical dilation experiment would be unnecessary if that momentum premise and the support coverage were established.

Run from RER with the archive mounted for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.force
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Force.lean")
~~~
