# A remote probe reads the sign of a source on a four-home release

**2a · A source and an independent detector.** Y and Z compare one electric work term. Two further homes, X and B, start their free comparison identically on both source histories. B reads whether its charge is one third of a unit. By B's third contact the additional probability of this outcome is **0.01294647** for positive work and **0.05367103** for negative work. A charge-silent relocation gives zero. The test uses the registered free exchanges. A third contact is necessary to distinguish the work signs with this detector.

**2b · Gravity.** The occupied route, the first possible arrival and the comparison generator within each pair remain fixed. A change in the probability of a return is therefore insufficient to infer a clock delay or contraction. The geometric quantity to test is area at matched proper volume, or equivalently to leading order a volume contrast at matched proper radius. These require independent calibration on this same source.

[Receipt](receipt.json) · [Native dynamics and independent interval verification](meter.py) · [Controls](test_meter.py) · [Lean identities](Response.lean) · [Earlier boundary comparison](../README.md)

## 1 · The four links and the retained outcomes

Level 10, job `20261216-v5-r13952-02`, seed 2026120113, shot 0. The [manifest](../../../../cloud/receipts/level10/manifest.json) SHA-256 is `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667`. The [verified excerpt](../level10.json) gives the following five homes and enrolled order.

| Role | Address | Opening label, archive | Opening label, follow-up |
|---|---:|---:|---:|
| X | 14224917 | 1 | 1 |
| B | 14224919 | 3 | 3 |
| Y | 14224950 | 6 | 6 |
| Z | 14224956 | 6 | 0 |
| D | 14224951 | 0 | 0 |

The archived comparison ranks are 1, 6, 7 and 8 for Y–D, X–B, Y–Z and Y–X respectively. The archive has $j_{YZ}=-3$ and a grant at X. All probabilities below are **simulated follow-ups** on the isolated contacts with that priority, a prepared vacancy at Z and a fixed exterior during each release. The reserve bank in the [preparation check](../boundary.py) permits the Z change by a label permutation. No cost of preparation or external supply is inferred. The v5 [primary](../../../../SPEC.md#primary) and [release](../../../../SPEC.md#release-and-detection) use the retained load, link and private records. A successful branch means X retained its original single. No new appointment is required for the free probe.

Start all internal links blank except that Y–Z has known outward reading $E$ at Y. Use the following comparisons on fresh copies.

1. Keep the strict Y–D opener with no electric change at Y. It leaves Y with the lower label 5 and D with 4. X–B holds its two colours. D takes no further part.
2. At Y–Z the fresh fair placement either keeps 5 at Y or sends it to Z. Y's recorded increment is 0 or $+3$. The incoming load report at the later Y–X visit distinguishes those placements as well.
3. Compare the histories in which X stays. With Y still holding 5, Y–X has equal loads. With Y vacant it is another fair placement. The selected probabilities **per launch** are $1/4$ for a hold and $1/8$ for an exchange followed by X staying. The receiver outcomes play no part in the selection.
4. Release the isolated B–X–Y–Z tree. The first layer activates X–B and Y–Z. The second activates Y–X. Repeat in that order. Each home counts continuing comparisons, including its waits. B is active at counts 1, 3 and 5. Use a fresh terminal measurement for each stop. Do not insert a measurement at count 3 into the count-5 run.

The initial words in B,X,Y,Z order are $(3,1,5,0)$ and $(3,1,0,5)$. Only the field on Y–Z changes, from $E$ to $E+3$. Both words have the same charge minus outward flux at the four homes, $(1,1,-3-E,E)$. Thus both reach exactly the same 24 words with the same internal field for each word. They have the same ordered Hamiltonians. Changing $E$ between the **two separate sign experiments** does change the prepared background. There is no comparison of opposite work signs at one fixed exterior.

## 2a · The held response

On this pair of histories Y measures the signed difference
$$
 w=\frac{(E+3)^2-E^2}{18}=\frac{2E+3}{6}.
$$
This is a difference of link energies between outcomes of one preparation. It differs from the ensemble mean $W$ of the earlier booking study. The only other primary encounter after it, Y–X, costs zero in these selected histories. B records $P_n=\Pr(q_B=1)$ with charges expressed in thirds. Equivalently B tests zero outward field on B–X. Write $\Delta P_n$ for exchange minus hold.

| Opening $E$ | Increment $w$ | $\Delta P_1$ | $\Delta P_3$ | $\Delta P_5$ |
|---:|---:|---:|---:|---:|
| 0 | $+1/2$ | 0 | $-5.7310965\times10^{-7}$ | 0.0129464690782 |
| −3 | $-1/2$ | 0 | $-5.7310965\times10^{-7}$ | 0.0536710259385 |
| 0, upper control | 0 | 0 | 0 | 0 |

**Why the early reading is blind to sign.** In an exchange block the off-diagonal magnitude is $g=\pi/4$. If the two diagonal electric phases differ by $d$, removing the common phase and squaring the traceless block gives $(g^2+d^2/4)I$. The one-contact probability is
$$
 p(d)=g^2\,\frac{\sin^2\sqrt{g^2+d^2/4}}{g^2+d^2/4}.
$$
Set $a=p(1/108)$ for a colour against a vacancy, $b=p(16/108)$ for a colour against the lower label and $p=p(w/6)$ for the source pair. At count 1 the charge at B is certain. The identity of the other colour is immaterial. At count 2 B waits. To cease seeing colour at count 3 the occupant of Y at count 1 must cross both intervening links in succession. Its two transfer probabilities are $a^2$ or $b^2$. The two alternatives have orthogonal records on the unmeasured remainder. The disjoint Y–Z exchange at count 3 leaves the B marginal invariant. Thus
$$
 P_3^{\rm hold}=1-(1-p)b^2-p a^2,\qquad
 P_3^{\rm exchange}=1-p b^2-(1-p)a^2,\qquad
 \Delta P_3=-(1-2p)(a^2-b^2).
$$
Since $p$ is even in $w$, neither absolute frequency nor its contrast resolves these two signs at count 3. B waits at count 4. Count 5 resolves them. In all selected arms the first noncolour outcome has positive probability at the same count 3.

**Independent verification.** The first calculation runs the [v5 comparison and release functions](../../../../dynamics.py), keeping both strict collar records. The second enumerates all 24 permutations independently. On the path orient the cuts left to right. For a word $v$, subtract the fixed exterior vector from its charges. The three cumulative sums through B, X and Y give the three cut fields. Sum their squares divided by 108 and add $\pi(I-S)/4$ for each active swap. At 160-bit precision the independent complex interval exponentials give probability radii below $10^{-32}$ and agree with the native calculation within $2\times10^{-12}$. They enclose $\Delta P_3$ between $-5.74$ and $-5.73$ times $10^{-7}$, and the two $\Delta P_5$ values in $(0.01294,0.01295)$ and $(0.05367,0.05368)$. This is a calculation of population means. Under independent sampling, $N$ accepted copies per arm give probability at most $4\exp(-N\Delta^2/2)$ of reversing a nonzero difference $\Delta$ by the two individual frequency errors. At risk .001 the small early contrast can require $2^{46}$ copies for this bound, versus $2^{17}$ for the positive-work late contrast.

**Discriminating controls.**

* Keep the upper label 4 at the opener by selecting the other signed Y–D report. Moving 4 against a vacancy leaves the electric term unchanged. Swapping the two neutral names commutes with every release generator and B's charge test. Their contrast is exactly zero at all stops.
* Omit the Y–X exchange during release and retain the electric phases. B always sees a colour. Alternatively remove the electric term in a changed-generator control. The two source labels can then be interchanged globally without affecting B. Both controls remove the signal.
* Include the lost X histories. They have weight $1/8$ per launch in each selected opener, and half the exchanges. The first-contact contrast becomes $-p(1/108)/2=-0.2499981358$ even on the charge-silent control. This large response comes from changing the launch at X. Conditioning was essential.

### Two independent readings of a mixture

Keep the total fraction of copies from each prepared $E$ fixed. Reweight only exchange versus hold **in the recorded ensembles**. Let $x,y$ be the signed transfers of probability from hold to exchange in the two sign experiments. This diagnostic does not change the fair law. The work change on the selected source term is $(x-y)/2$. Put $d=\Delta P_3$, and let $a_+,a_-$ denote the two $\Delta P_5$ entries. If B measures changes $u,v$ of its two frequencies, then
$$
 u=d(x+y),\qquad v=a_+x+a_-y,\qquad
 \frac{x-y}{2}=\frac{2dv-(a_++a_-)u}{2d(a_+-a_-)} .
$$
The determinant is approximately $-2.334\times10^{-8}$. The inverse is poorly conditioned. Either frequency by itself loses the signed work. In particular $x=y$ changes both frequencies with zero net work change, and $(x,y)$ proportional to $(a_-,-a_+)$ preserves the late frequency at nonzero work. These signed perturbations are feasible around any interior mixture. This proves minimality for the two indicated linear readings, with the preparations and selection known. A sole late reading can distinguish the two pure sign tests.

## 2b · Fixed volume and fixed radius

In the [finite Einstein tower](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1110) use a smooth geodesic rest slice with reference proper radius $\ell$. To leading order write $u=\delta V|_r/V_0$ and $v=\delta A|_r/A_0$ with $V_0=4\pi\ell^3/3$ and $A_0=4\pi\ell^2$. The small-ball expansions give $u=-\ell^2\delta R^{(3)}/30$ and $v=5u/3$. At fixed volume the fractional radial adjustment is $x=-u/3$, so $\delta A|_V/A_0=v+2x=u$. In dimensional units
$$
 \delta V|_r=\frac{\ell}{3}\delta A|_V+o(\ell^5).
$$
If $|3v-5u|\le\epsilon$ and $|u+3x|\le\delta$, the mismatch $|v+2x-u|$ is at most $(\epsilon+2\delta)/3$ before additional survey error. [Lean](Response.lean) verifies the identities and bound. The test suite checks the distinction on an auxiliary static round metric.

Consequently an **independent proper volume survey at matched proper radius** can test the same leading response as the fixed-volume area comparison. At a calibrated stationary reference it must give $\delta V|_r= -\ell\,\delta S_{\rm region}/(3\eta)$ to this order. Neither a fixed number of homes nor a fixed exchange tree measures either quantity. The positive B response has an explicit matter and electric explanation with identical transfer operators within each pair. Treating one frequency as a common signed linear area meter fails even for this measured work term. The transfer does not establish a universal clock shift, total conserved stress, a regional entropy derivative or a proper area reading. The [three residual bounds](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175) require all of them on one calibrated family.

## Replay

From the RER root with NumPy, SciPy and python-flint installed

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.response
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/entropy/response
python -B -W error -m "$pkg.meter"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Response.lean")
```
