# Can eighteen delays test an entire flight?

**[Can one ordinary opening test every radiation line?](../both_parities/README.md)** Owners 52 and 56 choose when to stop. In 98,304 simulated trials the ordinary return missed zero times. A phase change preserved every line count but caused 3,415 misses. Under exact work and address preservation, a perfect return on a blank launch fixes the radiation response on each active movement pattern. Finite precision limits the inference. A phase common to a whole pattern can escape it.

**Yes, for a repeatable free process with an unchanged blank reference.** The owners compare two possible times for the same electric pulse. One branch fires early and waits. The other waits and then fires. The pulse circuit reports success before the two alternatives are read out together. How often do they cancel at the predicted phase? A lost quantum, a wrong rotation or an extra record of which time fired can make the nominally dark port flash.

On the Level 1 simulation the port was dark except for **2 out of 525,769,130** successes across eighteen banks. All failures of the pulse circuit are counted separately. With the stated calibration allowance these counts give a simultaneous **99% confidence lower bound above 99.12%** on retention of any one-quantum packet at each of 262,146 ages, from 0 through 262,145. This includes superpositions with an untouched reference. The fitted quantity is a failure bound, with the phase fixed by a separate clock comparison before testing the signs. The counts are simulated binomial draws. No physical observations at this sensitivity are claimed.

[Choices](DESIGN.md) · [Replay](measure.py) · [Receipt](result.json) · [Composition in Lean](Clock.lean) · [Independent calculations](test_time.py)

## What the observers need

Use the whole 80-owner sphere of observer 0, Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart is archived. All launch and detector readings here are simulated follow-ups. Hold the charge preparation fixed, with no strict service available, zero magnetic centre and stationary gradient subtracted. Match continuing record counts of the participating owners by [c3 and c6](../../../SPEC.md#declared-construction). Use fresh copies. No control acts during the tested interval. The unobserved branch choice and the two-arm reference stay isolated from the process.

Each end of a seam reports its electric reading, with the two signs aligned. On blank copies take the covariance of the simultaneous commuting readings. Use all 26 positive eigenvalues and divide each corresponding linear combination by its own standard deviation. The resulting Xⱼ have unit variance. A simultaneous signed electric kick on Xⱼ factors into local kicks at the seams controlled by a common coherent register. The apparatus must undo its record of which command was given. This is a supplied distributed instrument.

Under the calibrated [oscillator and vacuum conventions](../quantum_flight/PROOF.md), Xⱼ is a creation plus an annihilation operator of one normalized mode. The electric covariance eigenvalues are κ k/(2ν), strictly increasing with k on this chart. The readout directions therefore pair in order with the 26 angles from the separate [52–56 clock](../../row_23/local_threshold/README.md). The clock supplies the trial prediction Uⱼ = exp(−i θⱼ). Once chosen, even wrong angles are legitimate settings for the interference inequality. A discrepancy raises the failure rate. The phases in this inference are the actual programmed phases. Calendar errors or different phase settings across arms require their own allowance.

## One bounded pulse with its own success report

Set a = 1/8 and s = a². Use the success operator

    B(X) = [8 exp(s/2) sin(aX) − exp(2s) sin(2aX)] / [8 exp(s/2) + exp(2s)].

Split each sine into opposite electric kicks. Prepare a coherent command register with probabilities proportional to the absolute coefficients. Apply the signed commands with their coefficient phases, unprepare the register, and flag its initial port. This realizes the displayed contraction. Every other port counts against success. Use a common register and one common success projection so that the apparatus cannot distinguish launch times.

On the vacuum the odd number m coefficient, apart from its sign and the common denominator, is (8−2ᵐ) aᵐ/√(m!). Even terms vanish. Two strengths are the minimum in the class of signed sine combinations cancelling the third term and retaining the first, since one nonzero sine has a nonzero third term. Put

    H(z) = 64 sinh(s z) − 16 sinh(2s z) + sinh(4s z).

The success probability is H(1) divided by the squared denominator, about **0.68009%**. The conditional one-quantum probability p = 36s/H(1) exceeds 0.999999992. The 26 successful vectors bⱼ are orthonormal. Their nearest ideal one-quantum vectors aⱼ obey ⟨aᵢ,bⱼ⟩ = √p δᵢⱼ after fixing signs. Thus the maps B and A from a normalized 26-component coefficient vector to the corresponding superpositions of bⱼ and aⱼ differ in operator norm by u = √(2−2√p). Here B without an argument denotes the normalized embedding. This calibration is needed only to name the excitation a single quantum. The interference test also has a meaning directly on the prepared vectors.

## What two launch times prove without a chosen propagation rule

Allow a common isometry T for one free count on the full system including unobserved records. The initial blank must recur with the same phase reference on the joint description, so the late launch gives the same vector bⱼ independent of age. A common vacuum phase is removed. This includes a stationary dilation with fresh blank auxiliaries. No Gaussian or passive evolution of the launched signal is assumed in this implication. A hidden clock that changes how launches are accepted can violate these premises.

For delay d compare Tᵈ bⱼ to Uⱼᵈ bⱼ. Apply the predicted phase to the late arm. On successful preparation the probability of the difference port is

    qⱼ(d) = ‖Tᵈ bⱼ − Uⱼᵈ bⱼ‖² / 4.

The simulation evaluates the cross amplitude H(Rⱼᵈ)/H(1) using the [native signed step](../quantum_flight/PROOF.md), Rⱼ its unrounded rotation. The port measures half of one minus the real part after multiplying by conjugate(Uⱼᵈ). Both alternatives have equal success probability. Choose a line uniformly before every attempt. Conditional on success it remains uniform. This equality and independence of the tested process from the setting except for the launched input are required. A controller reading the phase setting and manufacturing a matching answer could pass.

If the mean of the 26 dark fractions at a delay is at most e, the squared sum of the 26 error-column norms is at most 104 e. Cauchy bounds the operator norm by √(104 e). Tensoring with an untouched spectator gives the same bound. This is why one coherently timed comparison per basis vector can bound arbitrary superpositions. Direct line counts alone cannot do so.

Let D(n) = ‖Tⁿ B − B Uⁿ‖. Composition gives D(m+n) ≤ D(m)+D(n). Applying Tᵐ to both vectors before comparing them also gives D(n) ≤ D(m+n)+D(m). These are the [two inequalities](Clock.lean) behind signed addition. All physical comparisons run forward. Any signed sum of k measured delays gives an upper bound k√(104 e). In the finite construction, for n between powers h and 2h choose either h plus n−h or 2h minus 2h−n, using the latter only if 2h is in the list. Use repeated addition at the top. Induction over the stored costs shows at most **ten** terms suffice through 262145. A second enumeration by reachable sums checks every age. In particular 262145 = 131072 + 131072 + 1. There is no claim that this list of test delays is optimal.

Finally change B to A once at each end. The norm error is at most Δ = k√(104 e) + 2u. Orthogonal projection cannot increase norm, so the probability of missing the exclusively predicted quantum is at most Δ². No assumption on the energy, Gaussian character or dimension of leaked signals enters this bound. The result concerns persistence with dispersion. It makes no claim of binding or of material translation.

## Precision and detector controls

The ideal worst dark fraction is below 10⁻⁸. An absolute allowance of 10⁻⁶ on the normalized in-phase sign gives e = 5.1·10⁻⁷ and retention above 99.46%. For the separate count experiment use 2³² attempts per delay. Invert the exact conditional binomial lower tail at 0.01/18 on each bank and round each upper limit up. Add 0.0000005 to the largest limit for systematic error on a dark fraction. This gives Δ below 0.09356. The confidence applies to sampling of these banks only. An instrument with unequal herald efficiencies or a nonstationary blank needs a new error calculation.

For a preparation with exclusive overlap at least 0.9863 at release, the triangle inequality for purified distance gives retention at least 1−(√0.0137+Δ)², above 95.56% with this budget. This example uses the earlier [circuit benchmark](../quantum_flight/AUDIT.md) as a **conditional** input. Applying the two confidence statements together would cost up to two percentage points by a union bound. Transferring between different charge backgrounds requires the same transverse evolution, timing and calibrations. This bound alone cannot qualify a new preparation.

* **Permanent line record.** Mark one line in a fresh exterior register when occupied. The separate line counts are unchanged, yet the marked line loses early versus late coherence and the average dark fraction is at least 1/52. Mark all lines and the overlap of the normalized one-quantum component of each local pulse with the intended superposition drops to between 6.91% and 27.16% on the 101 illuminated seams. Leaving out a line would miss its mark entirely. A stopped flight gives a mean dark fraction above 15.94% at delay one.
* **Hidden calendar.** An apparatus that behaves normally through 131072 and removes the signal on count 131073 can pass all eighteen appointments. This alternative allows a changing blank clock outside the matched reference. It shows why time homogeneity with the stationary blank is substantive. The [receiver](../receiver_first/README.md) can directly retest 262145.
* **A local pulse.** Use one sine at 52–56 with strength 1/8, normalized by the local blank variance. On success its exclusive single component has weight s/sinh(s). Compare to a second single sine at each illuminated seam on fresh copies. At n the squared overlap is |sinh(s z)/sinh(s)|² where z is the normalized electric cross amplitude at that lag. Read both quadratures of the timing interference with a quarter turn on separate copies. At count zero 40–56 and 52–56 tie. By 262145 every bright reading differs from its own initial value by more than 10⁻⁶, and the home overlap is about 15.23%. The signal can persist without staying at home. The receipt retains the two source contacts, the home reading and the largest reading. A matching overlap by itself cannot identify a unique source.
* **Two-quantum substitution.** For the [price crossing](../../row_23/local_threshold/README.md), an alternative device maps exactly two quanta to one in line 16, recording the missing input in its environment. All other words pass. Every calibrated odd pulse misses this substitution. If the displacement power is S, with t on the incident line i, the two-quantum probability is exp(−S)(S+t−2tS+t S²/2). This follows by projecting (creationᵢ − conjugate(dᵢ))|d⟩ onto number two. On the ordinary four words the apparent 22-to-16 rate rises from 4.301 per million to over 3%. This is an open detector control. It exchanges work and is not a proposed closed process. Odd-input retention alone cannot certify the rare rates.

## Scope and replay

The choice of free step affects the measured phases and control readings. The inference accepts any common isometry passing this comparison, independently of the supplied model for generating counts. The preparation uses the declared ground and action calibration. The age test, common register, commanded pulse and cancellation of the third term were designed with the flight question known. The two-strength error changes with that choice. The [selection rule](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#the-forced-or-chosen-test) and the independent forecast still apply. No grade changes.

Divide scaled readings by `unit`. The field `one_mark` is the contribution from the marked line alone. The trial field `signs` gives the imaginary quadrature of the phase-corrected overlap by line. `flashes` counts all pulse successes. `dark` counts destructive-port events among those successes. From the repository root run

    p=model.candidate_laws.reciprocal_seam.openwave.row_04.clocked_impulses
    .venv/bin/python -B -m "$p.measure" --mounted
    .venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_time"
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/clocked_impulses/Clock.lean)
