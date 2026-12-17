# A charged pilot crosses the neutral fork

[Source forks](../relay/PLAN.md) · [Exact calculation](transmission.py) · [Recorded inputs and predictions](result.json) · [Full joint release checks](test_transmission.py)

**2a · At the second A–B visit, less pilot charge reaches the inside when the neutral single started inside.** All five incident pilot location probabilities agree across the four source alternatives. On the fair last transfers the change in penetration probability per unit increase of the inside source fraction is −0.045947945 for a positive pilot and −0.037218719 for a negative one. Reading the entering A–B field on that same copy removes the response. Thus this is interference during the registered release. The opening dates and first transit probabilities stay fixed.

**2b · Scope.** Both charges provide a real transmission measurement in a prepared material experiment. The exchange gates are fixed. The result supplies no change of light cone, proper lapse or transverse area. A response common to appropriately calibrated other probes would be an additional comparison.

## One extra home and a fixed preparation

Use [v5 Level 202](../../../../../cloud/receipts/level202-r13952/manifest.json), job 20261216-v5-r13952-02, shot zero, SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. All 249 neutral-on-vacancy forks in the [compact records](../relay/examples.npz) have a distinct enrolled predecessor E of A. None of those 249 extra indices belongs to a saved fork. In the first example A,B,C,D are 1365493789, 1365493791, 1365493786, 1365493788. E is the peer at A's earlier appointment, joined row 1207468. The four service order keys are 36, 37, 38 and 40. These keys select the order.

Prepare fresh copies of the five-home tree with four blank links and a fixed exterior for each pilot. E has label 1 or 5, charge $q=1$ or $-3$ in thirds. A has label 4. B,C,D are vacant. This additional stock and the isolation are supplied. In particular, the archive at A's earlier appointment had a signed change of +3 on 123 panels and zero on 126. The pilot comparison changes that preparation. No charged fifth stock on the archive is inferred.

In the [registered primary](../../../../../SPEC.md#primary), E–A sees two singles and preserves them. A–B then A–C and B–D give **exactly the original four terminal laws and source reports** with one common earlier report appended. The last two appointments are disjoint. In every branch the neutral single is at one of A,B,C,D and the pilot remains at E. All four fields are zero. Keep the full tape. The four equally probable source positions have orthogonal records. Let $x=\Pr(B\text{ or }D)$ refer to the **neutral** position immediately after this primary. At the natural reference $x=1/2$. Varying weights is a comparison of matched sharp ensembles. No private bit is needed. B's incoming report at B–D identifies its side, and the last local loads distinguish the two within a side.

Run the [tree release](../../../../../SPEC.md#release-and-detection) in the registered order E–A, A–B, then simultaneous A–C and B–D. Repeat. On E's **first** release visit ask whether the pilot remains at E. Sum both outcomes with their actual probabilities. This is a supplied local question. Use no further mark en route. On its second A–B visit A reads its outgoing electric level. It is $-q$ exactly when the pilot is inside B,D. This follows by summing charge conservation on B,D, since neither vacancy nor label 4 carries charge. At A this is the fifth local release appointment. At B it is the third. A separate copy may test incident populations or ask D for the pilot at its second B–D appointment.

## Fixed incidence and the crossing term

The electric cost relative to E equals $e=q^2/108$ times pilot depth on this tree. Transported flux is fixed by the pilot location. Set $g=\pi/4$, $s^2=g^2+e^2/4$. After removing the nearer site's common potential over a contact, the outward retention, inward retention and exchange amplitudes are
$$
 a_\pm=e^{-i(g+e/2)}(\cos s\pm i(e/2)\sin s/s),\qquad
 t=e^{-i(g+e/2)}ig\sin s/s .
$$
Let $p=|t|^2$, $r=1-p$. The first A–B hit probability is $p^2$. Because E's first answer separates the delayed launch from the direct launch, the pilot probabilities immediately before the second A–B activation, ordered A,B,C,D,E, are
$$
 (pr+pr^3,\ p^2r,\ p^2r,\ p^3,\ r^2+p^2r^2).
$$
Indeed the delayed mass $r$ then splits between A and E. The direct mass $p$ has already split between two arms, each using one further exchange, followed by the return opportunity from A to E. All terms are independent of the neutral position. For the positive pilot the incident A and B intensities are 0.312500932 and 0.124999068. Omitting E's question changes A's incident intensity by more than 0.13 across sources. This control explains why the probe includes that question.

Let $I_i$ denote these probabilities and $J_*=pI_A+rI_B+I_D$. Erasing coherence between A and B before the second crossing gives exactly $J_*$. For an unmarked crossing the answer for neutral start $h$ is
$$
 J_q(h)=J_*+2p^2r^2\operatorname{Re}\big[e^{-3ie}\overline{a_+}K_h\big],
 \qquad (K_A,K_B,K_C,K_D)=(\alpha,\alpha/2,\alpha,\bar\alpha),\quad
 \alpha=(1-i)/2 .
$$

To see the overlap, follow the direct launch. The neutral position $v$ immediately after this launch is E,B,C,D for starts A,B,C,D respectively. Write $S$ for a transposition and $V=\alpha I+\bar\alpha S$ for an exchange on a neutral and a vacancy. Just before the second A–B crossing the two interfering components have pilot at A and B. Removing their common launch amplitude, their scalar factors are $e^{-2ie}a_+^2 a_-$ and $e^{-5ie}t a_+$. The first moves to B and the second stays there. Their remaining neutral vectors have inner product
$$
 K_h=\langle S_{AB}V_{BD}v,\ V_{EA}V_{AC}S_{AB}v\rangle .
$$
Direct substitution gives the four values. The delayed launch lacks an incoming B path. Summing the two E answers gives the stated crossing term.

| Pilot | First hit | Second after A or C | Second after B | Second after D | Extra incoming mark |
|---|---:|---:|---:|---:|---:|
| +1 | .249996272 | .406220381 | .374983443 | .345561429 | .343746505 |
| −3 | .249698167 | .403862330 | .373664650 | .359622572 | .343466969 |

The same fixed pilot can therefore detect the side even for unknown subdivision within a side, in the sense that the two pure-side probability intervals are disjoint. In an arbitrary mixture a single rate confounds the side fraction with the B versus D weights. The positive-pilot fair-side prediction at D's next appointment is .299728066 outside versus .260702009 inside, calculated separately with the full word and flux basis.

## Removing the dependence on the split within a side

For both probes $J_q(A)=J_q(C)>J_q(B)>J_q(D)$. Each physical penetration probability drops for a transfer of mass from either outside alternative to either inside alternative. Neither single rate gives the required first derivative for every normalized weight variation. There is a two-setting binary comparison that does.

Set $h_q=J_q(B)-J_q(D)$ and $w=h_{-3}/(h_1+h_{-3})=0.323073071988\ldots$. With fixed probability $w$ use the positive pilot and count **outside**. Otherwise use the negative pilot and count **inside**. This calibration uses the gate, tree and detector, independently of the unknown source weights or any geometric target. The count rate is
$$
 Z=w(1-J_1)+(1-w)J_{-3}=0.465219491972\ldots-0.010349809423\ldots\,x .
$$
The B–D difference cancels identically. A–C was equal separately. This is a randomized comparison of two detector answers. The two individual flux probabilities above are the raw transmission measurements. Within these two binary charge settings, complementation is necessary for a nonconstant convex combination with equal B,D responses. An absolute error $\epsilon$ in $Z$ gives at most $97\epsilon$ error in $x$ under exact calibration.

At the natural reference the full D entropy derivative is $\log(2)\,dx$. Thus $dH_D+66.971975256\ldots\,dZ=0$ for **all** normalized source variations, by [the three-contrast criterion](../relay/Fork.lean). This coefficient is inferred from the readout. Identifying it as an independently calibrated gravitational coupling would need a further physical implication.

## Replay

The receipt uses 192-bit interval arithmetic for the response, with displayed probabilities within $10^{-12}$ of their analytic values. These are calculated probabilities. The tests exponentiate the full 20-word native sector including all transported fluxes, both orderings of the last disjoint contacts, the other positive colours, both marking controls and independent source mixtures.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.pilot
.venv/bin/python -B -m "$p.transmission"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/pilot
~~~
