# Can a pair have a modular clock when both ends are flat?

**Yes, on a specified pair of questions.** Sharing one fair orientation across a contact changes the joint reference even though each home alone sees the same unbiased input. Both neighbours can read the change. But the same native turn fails as a common modular interval when we change how the reference is prepared.

[Plan](CONTACT_PLAN.md) · [Service](contact.py) · [Reader](contact_trial.py) · [Books by digest and sign counts](contact.json) · [Replay](contact_replay.py) · [Checks](test_contact.py)

Experimental Janus Balance, OPH-04 and OPH-09. Janus is the reference candidate and the final law is unknown. This asks which **joint** reference can give an interaction in the two-spin description. A mask is the first of the signs in a public reply. An orientation is a private draw used to make that mask.

## 1 · A restriction on the repair

Suppose each home has an independent private source, with its local settings fixed. Each next message and retained reset are functions of this source and the messages already available to the home. Fix a possible complete public prefix of the communication with positive probability. Include addresses, choices, omissions and any timing information used by the rule. Require that consistency with this prefix can be checked locally, with no further hidden selection of runs.

Replay the fixed incoming messages at each home. The private sources that would emit its prescribed messages form a set depending only on that home and this prefix. The product of these sets gives exactly the sources of the complete prefix. Necessity follows by restriction. Sufficiency follows by induction in delivery order. Conditioning a product law on this product set preserves independence. In particular the retained inputs at distinct homes are independent given the prefix. This argument permits adaptive settings and arbitrary local memory.

If subsequent independent sharp probes determine a faithful two-spin reference in the product representation, it therefore factors. Its imaginary powers factor too. A question initially at one end stays at that end under the reference's modular flow. A later interaction deliberately introduced by a detector is still possible. The restriction concerns what the reference itself can generate.

This rules out an entire class of proposed generators before searching over local settings. It does not cover a reader who omits some messages, a joint private cause, an input pair at one home or a different observable algebra. A shared event counter in the [earlier experiment](ODDS.md) alone cannot break the restriction.

## 1 · Change one orientation

Take the same [matching](odds.py) and the [ordinary joint opening](PAIR.md) at each end. Home $i$ has a private sign $b_i$ and an acceptance sign $a_i$, positive on acceptance. Write $g=1/\sqrt5$. For each aim, the uniform first input and turn make the reported tag and $b_i$ independent and uniform. The [opening enumeration](test_pair.py) proves this even with the chosen axes fixed. The tag and sign thus reveal nothing about $a_i$, which has mean $g$ by the independent routing count.

In **split** the two orientations are independent. In **shared** a single fair orientation $m$ replaces the two independent ones. This is a declared random input at the matched contact. Neither home receives it as a message. The two public masks $x_i=m b_i$ are independent fair signs in either preparation, including conditional on both tags. All opening packets have the same joint distribution. In shared, conditioning on those packets leaves $m$ uniform and fixes $b_L b_R=s=x_L x_R$. The orientation is resampled on each edge and release. One binary common variable suffices. Under the independence assumptions above, a common variable with just one possible value cannot suffice.

Use $b_i a_i$ as the sign of a retained input at port 0. In **single** omit $a_i$ on the smaller address. In **muted** keep the shared opening and change the later probe only. Conditional on the opening packets the probability for input signs $u,v$ is

$$
\Pr(u,v)=\frac{1+sruv}{4},\qquad
r_{\rm split}=0,\quad r_{\rm shared}=r_{\rm muted}=g^2,\quad r_{\rm single}=g.
$$

Both one-home means vanish for every sharp direction. Let $Z$ be the sharp spin along port 0. With independent sharp comparisons at both ends, the [single-input response](DERIVATION.md) gives the product contrast on $p,q$ as $sr(u_p\cdot u_0)(u_q\cdot u_0)$. These questions span the spin product table. Its faithful reference in that description is

$$
\rho_s=(I+sr Z\otimes Z)/4.
$$

The [exact calculation](test_contact.py) checks all 144 products. The books directly test the axial pair. Pooling over $s$ loses the whole effect. Revealing $m$ also changes the conditional reference. The reference is taken **before** the axial measurement. The subsequent fresh probes test a map on new inputs.

## 2a · What the modular step would do

Use the positive cyclic order $(1,7,10,11,5)$ about 0 and angle $\alpha=2\pi/5$. Let $Q$ be the sharp question on 1. In the block of sender sign $\beta$ the two receiver weights have log ratio $s\beta L_r$ with $L_r=\log((1+r)/(1-r))$. Thus conjugation of $Q\otimes I$ by $\rho_s^{-it}$ gives

$$
\sum_{\beta=\pm1} Q(s\beta tL_r)\otimes(I+\beta Z)/2
$$

where $Q(\theta)$ is the rotated question. Indeed the relative eigenphase in each block is $-s\beta tL_r$. A sharp reading on the sender followed by the corresponding rotated question at the receiver gives exactly these outcome probabilities. Swapping the ends gives the reverse test. The tests concern separate settings with one measured control. The experiment does not realize arbitrary coherent evolution on all pairs or simultaneous incompatible questions.

For a fresh probe use the preceding masks $\sigma,\tau$ at receiver and sender. The receiver prepares the signed port $\sigma u_{10}$ and reads on 10. The sender prepares $\tau u_1$ and reads on 0, giving $\beta$ with conditional mean $g\tau$. On receiving this report the receiver moves the question at 1 by $ks\beta$ ring positions and records $w$. Muted keeps it at 1. The service uses a permutation and ordinary comparisons. The log ratio and the matrix calculation enter only in interpreting the readings.

Put $\theta=k\alpha$ for the native setting. Since port 10 is two places from 1, the three [planned scores](CONTACT_PLAN.md) are

$$
\begin{aligned}
M &= \mathbb E[\sigma w]=g^2+(1-g^2)\cos(2\alpha)\cos\theta,\\
E &= \mathbb E[\sigma s\beta w]=(1-g^2)\sin(2\alpha)\sin\theta,\\
W &= \mathbb E[\sigma s\tau w]=gE .
\end{aligned}
$$

The two nonzero coefficients recover both phase components. If the receiver ignores the fresh sender decision, even knowing $\tau$, then $E-gW=\mathbb E[\sigma s w(\beta-g\tau)]=0$ provided the remaining sender ticket is independent of the receiver. This is a test of dependence on the new message. It does not identify a travel time.

## 2b · What the paired observers read

Observers 0 and 1 on 20 homes and 0 and 8 on 80 homes are examples. Every pair computes the scores at both ends, using outgoing reports and delivered copies. They agree. The first and last homes agree on all openings. On both spheres each direction is tested once at one turn. On 80 homes both directions also test two turns. The following entries are **separate** results at negative and positive $s$ on 80 homes. The two probe columns use the smaller address as receiver.

| Preparation | Signed axial product | $E$ at one | $E$ at two |
| --- | ---: | ---: | ---: |
| Split | −.017, −.012 | .438, .446 | .287, .310 |
| Shared | .206, .193 | .457, .430 | .259, .259 |
| Single | .425, .445 | .453, .442 | .302, .279 |
| Muted | .197, .220 | −.004, −.006 | −.028, .004 |

All 192 planned means agree with their predictions within simultaneous 95 percent radii $\sqrt{2\log(7680)/N}$. Condition on the parities. Each mean uses one score per disjoint pair per release. This assumes independent ideal tickets across pairs, including one common orientation within each shared pair. Later probe masks are fair by fresh independent orientations. There is no independence requirement between means. The largest radius was below .169 on 20 homes and .069 on 80. The lower limit on $E-gW$ exceeded .094 in every controlled group on 80 homes. Every muted interval included zero.

**Two different controls are needed.** Split keeps the probe signal while losing the joint bias. No nontrivial modular step of its flat reference can explain the signal. Muted retains the joint bias while losing the signal. The reference permits an interaction. It does not compel the service to apply one.

## The interval that fails

Within shared or single, $t=\alpha/L_r$ implements one turn in both directions and $2t$ predicts the two-turn reading. There is **no** common value of $t$ for the two preparations, even allowing extra turns at the exact probabilities. Their gap ratio would have to be a ratio of integers of the form $1+5j$. But the two odds are $3/2$ and $(3+\sqrt5)/2$. An equality of their nonzero integer powers is impossible. Conjugating $\sqrt5$ to $-\sqrt5$ fixes the first odds and inverts the second.

The [finite check](test_contact.py) also uses only the signed means and calibrated port geometry. Intersect the simultaneous intervals under one $r$ per preparation and one phase per nominal first turn in each. They give $.13<r_{\rm shared}<.27$ and $.37<r_{\rm single}<.50$. Both have $-.07<M<.06$ and $E>0$. Thus the positive principal phases lie in $(1.13,1.36)$ radians and the gap ratio lies in $(1.40,4.21)$. Taking the shared phase on its principal branch, the implied single phase exceeds 1.36 and is less than $2\pi$. This excludes that common calibration even allowing an extra winding on single. At finite resolution an unrestricted number of turns on both remains open.

The rule still supplies the contact pairing, common orientation, retained reset and movement of questions. These are local settings on a specified pair. Identifying a field reference on a growing patch, its proper duration and any gravitational or mass reading remains open. This test makes no claim of a Collider run.

The [next test](RING.md) keeps the single opening and updates the turn from additional ordinary comparisons.

## Replay

The [plan](CONTACT_PLAN.md) fixes seeds and orders. Each group in the [receipt](contact.json) lists the two axial means and signed product followed by triples $M,E,W$ in probe order. Each cell gives negative then positive counts. The digest covers the concatenated book digests in seed order. The [audit](contact_replay.py) reconstructs the opening via the compatible vertices, turns by a native permutation and checks the signs, tags and deliveries. The first seed of each block gives the same books under all three orders.

~~~sh
python -B -m model.candidate_laws.janus_balance.contact_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_contact.py
~~~
