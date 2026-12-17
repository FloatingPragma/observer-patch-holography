# How much entropy does observer 0 recover from the two arms?

**2a · The comparison.** One binary detector at observer 0, sampled on many fresh copies, recovers the entropy of two specified finite arm algebras. An independent one-contact test with the same detector gives the first variation of that entropy at a particular reference. A reference with **identical sharp occupations and activation work** fails the same first law. A held detector comparison distinguishes these cases.

**2b · The gravitational question.** The first law gives a signed area target if this is the entropy of a physical ball at a stationary reference. A fixed-volume area test still needs a geometric calibration. A function only of the two arm occupancy sectors cannot cancel the measured variation.

[Site verification and comparisons](receipt.json) · [Reconstruction](arm.py) · [Spectral and control tests](test_arm.py) · [Scalar Lean checks](Arm.lean) · [Mirror protocol](../PLAN.md) · [Algebra scope](../audit/README.md)

## Registration

Use the [Level 202 registration](../sites.json) of v5 job `20261216-v5-r13952-02`, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Observer 0 is C at 1597151118. Its left arm has near, far and auxiliary preparation sites 1597151113, 1597151115, 1597151112. The right sites are 1597151119, 1597151117, 1597151114. The archive fixes the sites and priorities. These are simulated follow-ups on isolated guides, using the [recorded primary](../../../../SPEC.md#primary) with zero links and one neutral 4 or none. Use independent terminal cohorts. A completed central return counts the continuing visits at C. The activation test uses one isolated near–C contact, separately on each side with C empty. These counts give local event order.

A primary launch starts at near (P), auxiliary (R), or nowhere (V). Offer near–far, then far–auxiliary. The named delay in [phase.py](../phase.py) counts further unmonitored contacts on this triple. At the cut discard the auxiliary and ignore the earlier reports for purposes of the arm comparison. Keep their effect on all probabilities. Denote the arm's vacuum, near and far alternatives by $v,n,f$. One-arm effects form $\mathbb C\oplus M_2$ with coherence allowed between $n$ and $f$. On both arms the comparison space has real dimension 25. Occupation of each arm labels the centre. The normalized record functional is represented in the minimal block trace. Its entropy includes the Shannon term for the central weights and the mean entropy inside blocks, as in [EinsteinBranch.Entropy](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L7). This specifies exactly which comparisons are retained. The entropy of the untraced preparation tapes is a different quantity.

## An independently readable ceiling

Supply an equal choice of P and R independently at each side, with no delay and no sorting. This symmetric choice is experimental. Each source also reports whether the single stayed at its opening site, marked $+$, or left it, marked $-$. On these primary trees an opening single cannot return after leaving. A terminal test at its home suffices. The joint probabilities in eighths follow from the fair placements.

| Source record | $v$ | $n$ | $f$ |
|---|---:|---:|---:|
| P+ | 0 | 2 | 0 |
| P− | 1 | 0 | 1 |
| R+ | 2 | 0 | 0 |
| R− | 0 | 0 | 2 |

The four source records are equiprobable. The input reports and collars remove coherence between distinct placements. The reference per arm is $\sigma=\operatorname{diag}(3/8,1/4,3/8)$. The four calibration rows PP, PR, RP, RR in [the measured training records](../primary_train.json) recover both non-near to near log ratios between 0.40535 and 0.40559. The exact value is $\lambda=\log(3/2)$.

Two separate scores use the same source records.

* If the cut records only **near or absent**, there is one possible source record given near and three given absent. Every compatible record is equally likely. The score is log completion count, 0 or $\log 3$.
* If the cut resolves **vacant, near or far**, guess the source record given each result. The best probabilities are $2/3,1,2/3$. The score is minus the log of this conditional guessing probability, $\lambda,0,\lambda$. The literal completion counts here are $2,1,2$ and the two alternatives in each ambiguous class have unequal probabilities. Using $\log2$ would give the wrong slope.

Freeze both scores at the calibration. They refer to the stated four source records. Adding an unoccupied source to the completion alphabet, resolving another bit or updating the guessing probabilities after varying the preparation changes the experiment.

Write $N$ for the sum of the two near projections and $m=\langle N\rangle$. Let $r$ be the distribution of the two near bits for an arbitrary comparison $\rho$ on the full algebra. At the reference $\sigma_*=\sigma\otimes\sigma$ this distribution is $r_*$. The measured scores give two exact identities
$$
\begin{aligned}
 S(\rho)+\log(3/2)(2-m)&=\log16-D(\rho\Vert\sigma_*),\\
 H(r)+\log3(2-m)&=\log16-D(r\Vert r_*).
\end{aligned}
$$
Indeed the modular operator $-\log\sigma_*$ is $\log16\,I-\lambda(2I-N)$. The near-bit law has identical form with $\log3$. Substitution gives both identities. For the ceiling one can also resolve $\rho$ in the sharp basis. Diagonalization followed by this measurement mixes its eigenvalues by squared unitary entries, so concavity gives $S(\rho)\le H(\operatorname{diag}\rho)$. Apply the [scalar bound](Arm.lean) to the diagonal. Both inequalities saturate at the stated reference. This proves stationarity over all normalized variations there, including correlations and phases. The four-record interpretation is calibrated at that reference. The fixed-operator inequalities extend to delayed launches and V even where the original four-record alphabet has no physical reading.

## An independent source at the cut

At a fresh cut let C activate a single neutral exchange with one near home. Repeat separately for the other arm. Each activation uses the [registered exchange and work convention](../../../../../reciprocal_seam_v4/dynamics.py#L156). The blank control leaves C empty. If the near site holds 4 the exchange reaches C with probability $1/2$. If it is vacant the activated pair is empty. Compressing the exchange generator $\pi(I-\mathrm{Swap})/4$ against the vacant C gives $\pi|n\rangle\langle n|/4$. No far-site coherence changes this expectation. Thus for the sum $p_C$ of the two one-contact detection probabilities and the sum $W$ of the two active minus parked launch expectations in work units,
$$
 p_C=m/2,\quad W=3\pi p_C,\qquad
 \delta S=2\log(3/2)\,\delta p_C=\frac{2\log(3/2)}{3\pi}\,\delta W .
$$
The last equality follows from the saturated ceiling. The fine coefficient is 0.08604237 nats per work unit. The near-only coefficient is 0.23313277. The frequency relation needs no energy conversion. The work relation uses the declared six work units per phase. Neither simultaneous activation of overlapping links nor the energy of the full five-site guide enters. This is a contact energy comparison. It has no established conversion to total matter stress.

## What the recorded tests resolve

The [frozen forecast](../primary_forecast.json) uses 48 central returns on fresh preparations. The [held probes](../primary_held.json) read the two arms independently. This entropy analysis is retrospective. New simulated one-contact counts at C use fresh copies of the same 33 pairs. The [replay](arm.py) checks hashes, 924 held comparisons, and the activated and parked source calculations independently of the detector inverse.

* For each held pair consider replacing an infinitesimal fraction of reference copies by this pair. The central reconstruction and the activation test resolve the sign of $\delta S$ on the same 32 of 33 directions and agree on every resolved sign. The remaining pair R2,R1 has zero slope.
* For all 33 held pairs, the local probes resolve a lower entropy than the entropy of the sharp labels alone. Central predictions resolve this on 28 pairs. All 33 finite displacements have strictly positive relative entropy with lower bounds above 0.0299 nats.
* A variation of the PP, PR, RP, RR probabilities by $t(1,-1,-1,1)$ keeps both local arms and $W$ fixed. At central returns 1, 2 and 3 the exact occupancy slopes are $0,-1/256,69/4096$. The observed last two are $-0.00390714$ and $0.01684973$ within $0.000048$. Later central intensity changes even with zero first-order entropy response.

**Uncertainty.** On each independent product arm let $n,f,a,b$ denote near, far and the two tap probabilities of [the instrument](../instrument.py). Write the occupied off-diagonal as $x-iy$. Then $y=(n+f)/2-a$. On the left $x=(n+3f-a)/2-2b$ and on the right $x=f/2+a-2b$. The eigenvalues are $1-n-f$ and $(n+f\pm\|(n-f,2x,2y)\|)/2$. The script propagates the measured frequency bounds by the triangle inequality and takes the extrema of $-p\log p$ on each eigenvalue interval. Entropies add here because the held preparations are products. Correlated inputs require the joint taps. Each frequency uses $2^{36}$ trials. For a simultaneous radius $0.000012$ over at most 20,000 bins, the union bound gives risk below 0.000102. Central predictions use the frozen inversion allowance plus the direct reading radius. Exact dyadic probabilities check the resulting numerical enclosures.

### The sharpest control

On the left arm of the held R2,R1 pair, R2 has exactly the same $v,n,f$ probabilities as $\sigma$. Its occupied off-diagonal is $(-1+i)/8$. The first tap is $7/16$ instead of $5/16$. The central reconstruction gives $0.437497\pm0.003294$ and the left tap gives $0.437502\pm0.000012$. Its eigenvalues $3/8,1/2,1/8$ imply an entropy deficit $(3/8)\log(4/3)=0.10788078$ nats. The central reconstruction and direct sharp frequencies certify at least 0.08162 nats.

On actual mixtures $\rho(t)=(1/2+t)\sigma+(1/2-t)\rho_{R2}$, both signs are allowed. The activation reading and every sharp label probability are constant. At the midpoint the two occupied eigenvalues are $(5\pm\sqrt3)/16$. Differentiating gives
$$
 S'(0)=\frac{1}{4\sqrt3}\log\frac{5+\sqrt3}{5-\sqrt3}=0.10431524 .
$$
Thus the source law at the fair primary reference fails here for **every** gain. This is an independent discrimination of the reference, with the same one-contact energy reader.

## What remains for gravity

The [capacity criterion](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5120) requires an independent area and volume calibration. The coarse near-bit score is a genuine log completion count on the primary menu. The fine score is a calibrated guessing score. It is noncentral on $\mathbb C\oplus M_2$ because it separates near and far inside one occupied block. It cannot serve as the central log dimension of [the finite first-law split](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L108).

There is a direct control. On a selected fraction of P copies apply two extra near–far contacts, which swap the sites. The conditional change in $m$ is $-1/4$. Doing so on R gives $+1/2$. Randomizing these interventions realizes the two-sided one-arm path $\operatorname{diag}(3/8,1/4+t,3/8-t)$ near zero. All occupied-sector weights of the two arms stay fixed. Any score depending only on these central weights has zero derivative. The entropy derivative is $\lambda$.

If this last path represents a stationary proper ball at fixed volume and its regional entropy is the fine arm entropy, it requires $\eta A'|_V=-\lambda$. With entropy identification and stationarity errors $\epsilon,\delta$, respectively, $\big|\eta (A'|_V)+\lambda\big|$ is bounded by $\epsilon+\delta$. A calibrated area reader blind to this transfer would then have residual at least $\lambda-\epsilon$. These statements do not assert that the contact guide fixes a volume. The [homogeneous small-ball gain](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5318) must scale as $2\pi\ell/5$ per unit physical energy. The constant contact gain alone cannot supply that radius dependence. The physical reference, stress normalization, measured volume and area, refinement errors and comparison of rest frames remain required.

## Replay from RER

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.entropy
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/mirror/entropy
python -B -W error -m "$pkg.arm"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Arm.lean")
```
