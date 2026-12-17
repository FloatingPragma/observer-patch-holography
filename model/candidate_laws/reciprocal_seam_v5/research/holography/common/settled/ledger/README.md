# What the charged neighbours contribute at fork 204

**2a · Measured action.** A local seven-visit test distinguishes the exchange action of the neutral single beside a charged neighbour from the action beside a vacancy. Both have the same diagonal pulse cost, $\pi/4$ in the registered phase convention. The **extra** cost of replacing a vacancy by the neutral is zero beside a charge. The two readings make different predictions.

**2b · Source test.** The calibrated action available at the moving single obeys an exact discrete continuity equation. Its cumulative value on returns to the birth contact measures a causal entropy contribution to within $2.252\,10^{-9}$ nats per return. The **initial** generator, the first activation of every contact and the fixed-exposure electric work all miss the left-right asymmetry of the widest centred interval. A control reverses the sign of the stopped electric contribution with exactly the same monitored motion.

[Plan](PLAN.md) · [Phase comparison](phase.py) · [Work calculation](work.py) · [Receipt](readings.json) · [Checks](test_work.py)

## The observed preparation

Use [the eight homes](../journey/electric.py) in the [111-home opening](../returns/sites.json), SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Level 202, job 20261216-v5-r13952-02, shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.

Add 1600534000 to the home numbers 550,729,731,730,777,782,783,780. Their indices are 3 through 10. Contact $j$ joins $j$ to $j+1$. The initial electric links are zero except for $F_9=4$. To resolve colours, propagate all possible outputs of the measured primary loads and signed changes in service order. A missing exterior history admits all labels consistent with the incoming load. Keeping separate sets at each home enlarges the alternatives. After intersecting with the terminal loads the eight sets are singletons, giving $(2,1,0,0,0,4,1,2)$.

The archive selected D. As in the [source comparison](../returns/README.md), keep the neutral guard, park E and vary only the placement weight on new primary copies. The neutral 4 is in C,A or B,D, indices 5,6 or 7,8, fair within either arm. Let $x$ be the weight of B,D. The derivative transfers one unit from AC to BD at $x=1/2$. No net stock is added. All repeated pulses below are [follow-ups](../../../../../SPEC.md#release-and-detection).

## The pulse beside a charge, independently of entropy

Isolate A–B then B–D on B-terminal copies. The first, third and fifth B return probabilities are $1/2,1/8,29/32$. The [three-visit inversion](../stress/README.md) gives the offset $\epsilon_{40}=g=\pi/4$ relative to a vacant pair, with the fifth reading held out. Use the registered exchange magnitude $g$, sign convention, electric term $F^2/108$, common unordered pair offsets and no additional relative phases. For charge $c$ let $\delta_4=\epsilon_{4c}-g$ and $\delta_0=\epsilon_{0c}-g$. They may differ.

Now isolate D–783 then B–D. Each pulse touches D. On separate copies compare all three terminal labels to their launch after specified D visits. Use both B-terminal and D-terminal launches, with stocks $(4,0,c)$ or $(0,4,c)$ on B,D,783. The observed neighbour is $c=1$. A separate marked 783–780 exchange supplies $c=2$ with probability $1/2$, recording both alternatives. Its equal charges leave the initial field intact.

Put $d=1/216$, $a=\sqrt{g^2+d^2}$, $p=(g\sin a/a)^2$, and $\phi=\arg(\cos a+i d\sin a/a)$. A charged transfer from 783 into D changes the field square from zero to one. Of the paths returning the original word after three visits, one stayed throughout. The other exchanged on the first and third visits. The middle contact sees a charge only on the second path. The return probability for B-terminal uses $\delta_4$ and D-terminal uses $\delta_0$ in
$$
 W(\delta)=(1-p)\big[(1-p)\cos^2g+p^2
       -2p\cos g\sqrt{1-p}\cos(\phi+3d+\delta)\big].
$$
Here $3d$ includes the unchanged outer electric cost $2d$ during the middle visit. Both give $W=0.000048921994$. Removing the selected occupied-pair offset keeps the single-contact transfer rates but changes this answer to **0.06976112**.

Each three-visit answer permits $0$ or $z=-2(\phi+3d)$ modulo $2\pi$. A **seventh D visit on the B launch** separates the four possibilities.

| $(\delta_4,\delta_0)$ | Return |
|---|---:|
| $(0,0)$ | 0.031396073 |
| $(0,z)$ | 0.031957759 |
| $(z,0)$ | 0.031224947 |
| $(z,z)$ | 0.031249387 |

The first row is the registered reading. A 190-bit interval calculation certifies separations from that reading above 0.00014, conditional on the exact third-visit comparison. The full typed generator verifies the free trial. The calibration fixes offsets on the stated principal branch. It does not rule out arbitrary added energies with identical measured phases. The registered rule carries the same exchange term to the other electric levels.

## Two actions and one flux

For a sharp pair the activation reading is the generator with the exchange on minus the field-only generator. It is $g$ for unequal labels and zero for equal labels. In [the work reader](../../../../../base/release.py) the bank unit is six times the phase. All numbers here are radians. At the unique neutral single, any incident active edge has unequal labels. Let $N_i$ indicate a single at charge zero and $a_i=gN_i$. This is the pulse action that can be activated at the tagged home, measurable on fresh copies by the calibrated pair rule. On every sharp exchange the current is $g$ times the signed passage of this marker. In particular
$$
 a'_i-a_i=J_{i-1,i}-J_{i,i+1}.
$$
The same equation holds after summing through any regional boundary, with no common elapsed time required. The tests check both allowed transitions for every phase and placement. One must count the available pulse **once per marker**. This is an independently calibrated scalar and flux. It does not establish conserved regional energy and momentum in a common metric.

As a control replace 4 by a vacancy on a matched sharp copy. Hold charges and fields fixed. Against that copy the excess activation is $g$ beside a vacancy and **zero** beside a charged single. A charged neighbour already activates the exchange against a vacancy. This distinguishes the conserved availability from the marginal cost of the marker.

## Initial generator and first work

With contacts in order 3 through 9 let $b=(0,0,-1,0,1,0,0)$. At launch the exchange slope is $g b$. The AB occupancy probability remains $1/2$, and neither outer charged neighbour can match a vacancy or 4. Every field slope vanishes. This is a comparison of independently activated terms at launch.

For the actual first round the disjoint layers are $(3,9,6),(4,8),(7,5)$. At 4 and 8 a charged neighbour enters C or D with the same probability $p$. At AB the marker is on either output home with probability $1/4$ each. Thus the AC unequal probability is $p+(1-p)[(1-x)/2+1/4]$, with $x$ replacing $1-x$ on BD. The resulting first-activation slope is
$$
  g\frac{1-p}{2}\,b=0.250001864167\,g b.
$$
The free and fully monitored first rounds agree on these activation means. Alternative incoming exchange orientations on either final contact cannot interfere in that expectation since the untouched records of the other homes distinguish them. The calculation checks both on all four 1,680-word sectors.

The mean change of the monitored electric phase is $(0,p,p^2,0,p^2,p,0)/108$ on every launch. More generally any **fixed** sequence of sharply measured charge and electric readings has identical law for every $x$. Couple the releases with the same permutations. Exchange probabilities depend only on charges and field. For equal charges a fair exchange of labels works, including a harmless latent permutation of identical labels. The fields evolve identically. This covers arbitrary fixed durations and stopping rules based solely on charges. A neutral-dependent stop need not have this property.

For the flat weight $w(j)=(j-a)(b-j)/(b-a)$ on a cut containing both birth pairs, averaging $w$ at the two home positions $j\pm1/2$ gives $w(j)-1/[4(b-a)]$. The common offset cancels. The marker's **initial** weighted slope equals that of the isolated launch generator. All the initial and first-round moments above vanish at the centred cut $(2,10)$ for any reflection-symmetric weight, including a static de Sitter weight. This rules out correcting the measured asymmetric count by adding these first work terms.

## The stopped comparison

Follow [the registered monitored sequence](../journey/electric.py). At contacts 2 and 10 ask only whether the marker has arrived and stop before exchange. Count the initial endpoint and every later incoming marker on the original birth contact before exit. Let $B$ be this count. On each such occasion a fresh copy can measure the active pulse there. This gives $A_{\rm visits}=gB$, including the independently read initial activation. It is a cumulative opportunity count in action units. It is not work stored at launch.

For the first endpoint use its fair conditional entropy. For each later counted visit use the conditional entropy of its outgoing endpoint given **all preceding sharp reports**, before the new exchange. This causal sum $S_*$ excludes the stopping record and the other outcome letters. At a vacant partner the fresh entropy equals $\ln2$. At a charged partner the exchange probability is determined by the two recorded field squares. Over every reachable birth contact the binary entropy deficit is below $2.252\,10^{-9}$ nats. Therefore each launch arm satisfies
$$
 0\le \frac{4\ln2}{\pi}\mathbb E A_{\rm visits}-S_*
 \le 2.252\,10^{-9}\,\mathbb E(B-1).
$$
This addresses an actual conditional entropy contribution. Further conditioning on future reports or erasing prior reports changes the question.

| At $(2,10)$ | AC launch | BD launch | Slope |
|---|---:|---:|---:|
| Cumulative activation divided by $g$ | 3.75026272 | 3.75077634 | +0.00051362 |
| Vacancy-subtracted activation divided by $g$ | 2.42401327 | 2.42426103 | +0.00024776 |

The resulting $S_*$ slope is $0.00035601$ nats within $8\,10^{-8}$. The difference between the two rows is the activation already available against the charge. This contribution matters to the entropy comparison even though it cannot repair the centred **initial** stress moment.

## Electric work when the marker stops the trial

One pulse preserves its full active generator in expectation before a terminal mark. After a sharp mark the exchange diagonal returns to the same $g$ or zero as before the pulse. The resulting mean change in the active generator is exactly the electric increment. Switching off the same pulse removes the activation. A sum of those electric increments telescopes to the change of the measured field squares divided by 108. It includes the effect of monitoring. One may not silently add it as conserved matter energy.

For the last link write $F_9=B_0+h$, where $B_0$ is the initial field and $h$ indicates that the rightmost home lost its charge. A transition changing $h$ has
$$
 \Delta F_9^2=(2B_0+1)\Delta h.
$$
Consequently $B_0\mapsto-1-B_0$ preserves **every** monitored stock history and waiting rule while reversing the last electric increment. The other field increments stay fixed. The two settings are distinguished by the signed electric record. They have different fixed exterior accounts. Only $+4$ is the archived setting.

| $B_0$ | Slope of birth count | Slope of $\sum_j w(j)\Delta F_j^2/108$ at exit |
|---|---:|---:|
| +4 | +0.00051362 | +0.01030503 |
| −5 | +0.00051362 | −0.01287229 |
| 0 | 0 | 0 |
| −1 | 0 | −0.00257518 |

Thus a common multiple of this stopped electric work cannot supply the missing slope. Even on the actual opening alone, borrowing the flat two-end normalization $\pi^2 d=4\ln2\,\tau$ would yield **0.0181893** nats from the weighted stopped increment. The measured return contribution is about 51 times smaller.

**Verification and scope.** The 2,520-state solve uses the recorded comparison order, neutral position and four charged positions. It sums to the first boundary mark, without truncating long paths. Rounding the candidate readings to $10^{-12}$ and using integer arithmetic with a $10^{-14}$ allowance on each hop gives Bellman errors below $10^{-10}$. The positive step-count solution bounds the inverse row sums by 400, so each expectation is accurate to $4\,10^{-8}$ and each slope to $8\,10^{-8}$ before weighting. These are numerical bounds on law predictions. They are not sampling errors on the one archived shot.

The [regional entropy criterion](../../../../../SCORECARD.md#2--the-patches-hold-a-shared-world) still needs a physical bulk register, proper normalization and identified normal stress. [Conservation](../../../../../SCORECARD.md#2--the-patches-hold-a-shared-world) needs the momentum flux and covariant conservation of that same stress. A regional count of activation opportunities establishes neither by itself.

Run from RER

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.ledger.work
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/ledger
```
