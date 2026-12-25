# Can an incomplete comparison generate a phase?

Janus Retain is experimental. The final law remains open.
[Plan](PLAN.md) · [Conditional update](SYMMETRY.md) · [Finite search](loops.py) · [Screen experiment](loop_trial.py)

## 2a · A turn without a phase setting

Send a sequence of questions to one home. Label each reply by the direction of its signed answer. Group the two fair pulse labels that give this answer. Write $a$ for a prefix probability and $v$ for that probability times the three response coordinates of the next sharp question. Given the signed direction $n$, put $z=n\cdot v$. The [partial update](law.py) sends $(a,v)$ to $g B_n(a,v)$ with $g=1/\sqrt5$ and

$$
B_n(a,v)=\left(\frac{\sqrt5 a+z}{2},\
 v+\frac{a+(\sqrt5-2)z}{2}n\right).
$$

The transverse part is unchanged in $B_n$. In the axial plane the diagonal entries are $\sqrt5/2$ and the off-diagonal entries $1/2$. Consequently $B_n$ preserves $a^2-|v|^2$, has determinant one and inverse $B_{-n}$. This is a Lorentz transformation **of the probability and contrast coordinates**. No distance, speed or clock reading enters it.

For a signed sequence $W$ let $B_W$ be the product in answer order, with the first operation on the right. A return means $B_W(1,0)=(1,0)$. Equivalently its occurrence probability is independent of every native preparation. To see the reverse implication, a constant first coordinate on the twelve inputs forces the spatial part of the first row to vanish. Preservation of the form and positivity then fix that row and column. The remaining block is a proper rotation $R_W$. Each such sequence of length $k$ has probability $g^k$ and acts conditionally by $r\mapsto R_W r$. Replacing every signed direction by its opposite conjugates the product by spatial inversion and preserves this rotation. Reversing the sequence gives its inverse.

### Six comparisons suffice

Directions below are port numbers. In order of receipt take

$$
W=(0,0,8,9,2,2),\qquad V=(0,0,2,4,1,7,3,3).
$$

For instance $(0,0,8)$ and $(1,1,10)$ give identical images of the balanced preparation. Following the first by the inverse of the second gives $W$. For a minimality check cancel adjacent opposite directions. Split a remaining return into a prefix and an inverse suffix. Their images of $(1,0)$ coincide. If the total length is between one and five the two paths are distinct, both of length at most three and at least one of length at most two. The [exact search](loops.json) checks the empty path, 12 single, 132 double and 1,452 triple reduced paths using the native Gram table. The first coincidences involve two triples. This proves minimal length only for a nonidentity return made of these signed weak answers.

### Two angles without a common period

From the six native axes, $\operatorname{tr}R=\sum_i u_i\cdot R u_i/2$. Exact evaluation gives

$$
\cos\alpha=\frac{7+39\sqrt5}{100},\qquad
\cos\beta=\frac{31+8\sqrt5}{50}.
$$

Thus $\alpha$ is about 0.34206 and $\beta$ about 0.21124 radians. Write $K=\mathbb Q(\sqrt5)$ and $c$ for either cosine. The phase lies in $K(\sqrt{c^2-1})$. Neither phase is a root of unity since $2c$ has noninteger field trace, respectively $7/25$ and $62/25$, whereas the sum of a root of unity and its inverse is an algebraic integer. The two quadratic extensions are distinct. The norms of $c^2-1$ are $29\cdot372^2/100^4$ and $41\cdot79^2/50^4$. Their quotient cannot be a rational square and hence the elements cannot differ by a square in $K$. The fields intersect only in $K$. If the angles were rationally related, equal positive powers of their phases would belong to this real intersection, hence equal $1$ or $-1$. This contradicts the trace check.

The [tests](test_loops.py) enumerate the private switch alternatives on both paths and their reversals, for every native input. At a fixed successful path the qubit description gives a reversible conjugation by the spin lift of $R_W$. The response determines the rotation, leaving the lift sign undetermined. This identifies no physical spin.

## 1 · Why the successful paths cannot keep a free clock running

Even adaptive questions of this type admit at most $2^k$ decision paths for fixed settings and orientation coins. Equivalently include both fair public pulse labels, giving at most $4^k$ paths of probability $(g/2)^k$ each on return. Hence the chance of any return after $k$ weak comparisons is at most $(2/\sqrt5)^k$. The inequality concerns fixed lengths and the actual weak switch. It leaves separate correction questions and other registers open.

Grouping histories cannot produce a perfect rotation on all native inputs at higher probability. Each output on a unit input lies in the unit ball. An average on its boundary requires all its positive-weight components to be identical. Thus each contributing sequence must implement that same rotation for every native input. Its mass is affine. Applying the [two-pole argument](DERIVATION.md#2a--the-best-announced-correction) after undoing the rotation makes that mass constant. Each contributing sequence was already a return. A full history of weak replies has strictly positive mass on every input.

The irrational ratio supplies one hypothesis of the [two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean). The two operations take different numbers of comparisons. Requiring both paths to succeed changes the ensemble of histories. Independent readings with the same elapsed-time distribution and vanishing mean phase deficits remain open. No rate in seconds follows from either angle.

## 2b · Changing the order changes the reading

In the [reserved experiment](PLAN.md) every home opens sharply at 1. Even authors use the six requests $W$. Odd authors reverse their order. After the six weak questions all ask sharply on port 0. Both possible returns in each arm have six equal decisions, all positive or all negative. [Enumerating all 64 alternatives](loops.py) gives no other return. The reader uses the signed opening copied to home 0, and the decision signs confirmed by the successive service peers. The final score is the product of opening and late signs. The protocol keeps all later services and deliveries. An independent replay reconstructs the private tables by unnormalized prefix products and checks every receipt.

| Order | Reading | Prediction | [Records](loop_trial.json) | Mean | Radius |
|---|---|---:|---:|---:|---:|
| Forward | Return fraction | 0.0160 | 327 / 20,480 | 0.0160 | 0.0116 |
| Reverse | Return fraction | 0.0160 | 337 / 20,480 | 0.0165 | 0.0116 |
| Forward | Sign product on return | 0.1401 | 49 / 327 | 0.1498 | 0.1831 |
| Reverse | Sign product on return | 0.7106 | 233 / 337 | 0.6914 | 0.1804 |
| Forward | All sign products | 0.3267 | 6,836 / 20,480 | 0.3338 | 0.0232 |
| Reverse | All sign products | 0.3190 | 6,556 / 20,480 | 0.3201 | 0.0232 |

The radii use [the same uncertainty calculation](README.md#2b--what-the-observers-compared) for six comparisons across 512 independent 80 home screens. Each arm excludes the identity prediction $1/\sqrt5$ on return. The two conditional intervals separate. The unconditional intervals overlap. Reversing the order is an apparatus choice. The reading establishes an order effect on these selected branches. This does not demonstrate a phase ticking during free motion.

The receipt lists $[\text{count},\text{sum of products}]$ for the 64 strings in binary order, first answer most significant, minus coded one. [Replay](README.md#replay) also covers this experiment. Run `python -B -m model.candidate_laws.janus_retain.loops` and `python -B -m model.candidate_laws.janus_retain.loop_trial` for the two receipts.
