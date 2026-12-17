# A contact phase inferred from thirteen detector readings

[Measurement panel](README.md) · [Primary counts](primary_train.json) · [Inversion](phase.py) · [Path algebra](verify.py) · [Lean](Contact.lean) · [Transfer](transfer.json)

**2a · What the observer learns.** Within a symmetric, neutral-number-conserving, spatially uniform two-site unitary model of the release, measured charge-neutral occupancies determine a two-occupation phase of magnitude $\pi/2$ relative to the determinant of the one-occupation block. Its sign depends on the convention for complex orientation. The finite-value statement concerns the exact v5 transition probabilities. For the [simulated measurements](primary_result.json) the estimate is 1.57076606 radians, and the conditional region lies within 0.01 radians of a quarter turn. No physical duration or energy conversion enters.

Use the [same five stations](sites.json) with observer 0 at C, v5 job `20261216-v5-r13952-02`, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Use the same vacant central detector, isolated guide, two public primary offers on each arm and fresh copies. The contacts and their priority are archived. The probabilities and counts in this test are simulated follow-ups. Assume one coherent gate at every release contact, vacuum amplitude one after removing the overall phase, one-single block and both-occupied amplitude
$$
 U_1=\begin{pmatrix}a&b\\b&a\end{pmatrix},\qquad U_{11}=z,\qquad |z|=1.
$$
Both singles have label 4. The primary reports remain distinct. Unmonitored release makes no new placement reports. Different hardware or restrictions on the allowed histories would require another identification test.

## Four one-arm readings

Openings P, R and V put a single at near, at the spare or nowhere. After both primary offers the P distribution over near, far and spare is $(1/2,1/4,1/4)$ and R gives $(0,1/2,1/2)$. The difference of expected readings $2P-R$ therefore gives the near start N including for experiments using the spare. After parking the spare, $2R-V$ gives the far start F. These are measured contrasts, not selected trials.

On separate cohorts record far occupancy after the first near–far release contact and near occupancy after three contacts near–far, far–spare, near–far. The exact measurements for P and R are
$$
 \begin{pmatrix}3/8&9/32\\1/4&7/16\end{pmatrix}.
$$
The N contrast gives $p=|b|^2=1/2$ and $h=|a^2+ab^2|^2=1/8$. With $d=1-p$, unitarity gives $b/a=\pm i\sqrt{p/d}$ so
$$
 h=d^2+d p^2-2dp\operatorname{Re} a.
$$
Thus $\operatorname{Re}a=1/2$ and $|\operatorname{Im}a|=1/2$. Choose $a=(1-i)/2,\ b=(1+i)/2$. Complex conjugation on all amplitudes preserves sharp probabilities in these trials. On a bipartite guide multiplying single-site basis vectors on alternate sites by $-1$ reverses the sign of $b$ without changing these preparations or sharp observations. Those two conventions exhaust the one-single ambiguity in the assumed model.

## Nine two-arm readings

Use V, P and R at each side, no intervening unmonitored delay, then park the spare on both sides. C measures occupancy after its second complete return. Rows name the minus arm in that order and columns the plus arm.
$$
 D=\begin{pmatrix}
  0&5/16&1/8\\
  7/128&87/256&29/128\\
  5/64&45/128&15/64
 \end{pmatrix}.
$$
With $F=(-1,0,2)$ and $N=(0,2,-1)$, $FDF^t=17/32$ and $NDF^t=13/32$. [Symbolic enumeration](verify.py) follows the two single labels through eight contacts. A path with two occupied ends acquires $z$, an empty pair gets 1, and a mixed pair gets $a$ on staying and $b$ on swapping. Add amplitudes at each final word before squaring. For $z=x+iy$ the two equations become
$$
 32P_{FF}=19-2x+6y,\qquad 32P_{NF}=11+2x+2y.
$$
Consequently $x=12P_{NF}-4P_{FF}-7/4=1$ and $y=4(P_{FF}+P_{NF})-15/4=0$. This gives $\chi=z/\det U_1=i$ in the chosen orientation. A passive determinant lift instead gives $\chi=1$ and the two probabilities $13/32$ and $9/32$. Under the stated hypotheses, composing the identified gate determines the sharp occupation predictions on other bipartite neutral release guides with specified initial preparation, ordering and exterior. No physical orientation of an external phase reference is supplied by this test.

The [interval replay](phase.py) puts each of the 13 observed proportions in a radius $0.000012$ interval under the [joint sampling bound](README.md#finite-counts-and-controls). It partitions each of the two N contrasts into 32 intervals of total width $6\epsilon$, evaluates the two-occupation coefficients with the perturbed $a,b$, and checks the determinant avoids zero on all boxes. At 160-bit precision every resulting phase deviation from $\pi/2$ is less than 0.01 in this convention. The two primary mixing weights are supplied by the law and checked independently through its branches. The bound assumes this preparation and gate family.

## What interaction is resolved?

For a release with no electric field cost the exact gate just identified has principal dimensionless generator
$$
 H=\tfrac{\pi}{4}(I-\mathrm{Swap})
 =\tfrac{\pi}{4}\left[n_i+n_j-2n_i n_j-
   \sigma_i^+\sigma_j^--\sigma_i^-\sigma_j^+\right].
$$
Here $n$ is a binary occupation and the raising and lowering operators switch vacancy and label 4. This hard-core exchange has an adjacent occupation term $-\pi n_i n_j/2$ per contact in that logarithm. The statement is about this finite response. Selecting a physical Hamiltonian from a stroboscopic phase requires a branch and a proper clock.

A second check uses only the [three sharp probabilities](result.json) for the two separate launches and the joint one. With a near minus and far plus launch at return two, these are $1/32,1/4,13/32$. The joint hit exceeds the sum by $1/8$. With two primary P starts at return three the probabilities are $23/256,11/64,1135/4096$, giving excess $63/4096$. Each exceeds the three-error allowance. For a passive additive expected occupation and ideal sharp hit, the probability of any hit cannot exceed the expected count. The data exclude that specified reader, including independent arrivals and passive identical bosons with orthogonal inputs into a single output mode. A nonlinear detector coupled to another field, or a different continuum sector, remains a distinct hypothesis.

## Transfer beyond the calibrated five stations

[Replay](transfer.py) uses the central point estimates from the thirteen counts, normalizing the fitted $z$ to unit modulus. It supplies the team's route registration, public primary mixing and contact orders, and predicts independently simulated terminal outcomes after stops 1–64 on four seven-site guides at Levels 1, 4 and two Level 202 placements. No guide phase was refitted. All 14,336 recorded frequencies are within 0.00055, maximum discrepancy 0.00022940. Replacing $z$ by $\det U_1$ while keeping the single propagation gives 9,114 misses among 10,752 two-launch frequencies.

This is a retrospective comparison on the existing tracking counts. The [saved input hashes](transfer.json) specify the three files. For $2^{25}$ trials per setting the separate sampling bound for this fixed comparison is below 0.000611. It covers the tracking noise only. Propagating the entire thirteen-readout confidence set through 64 stops would give a different uncertainty question. A detector gain, proper rest energy, free spatial motion, de Sitter expansion or gravity is not fixed by this phase.

See the [one-dimensional signed wave response](propagation/README.md) for independent receiver predictions and the [two-mark comparison](scale/README.md) for a direct test of a proposed scalar reading.
