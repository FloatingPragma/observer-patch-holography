# Can three native comparisons rule out a common local answer table?

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a proposed identification behind OPH-04 and OPH-05. The [full joint step](JOINT_STEP.md) would violate a bound on local replies. Here we start only from three comparisons and a constraint on the individual homes. No simultaneous nonlocal outcome is programmed.

## 1 · Substrate

Use the [single opening](CONTACT.md) and its matching on the full 80-home chart. Order each pair by address. Multiply the public masks to get $s$. Read the retained inputs axially on page 1. Starting on pages 2 and 7 use fresh port-1 probes at both homes. First ask both on 0. Next ask the left home on 0 and use its answer to rotate the right question. Repeat with the roles reversed. Each directed comparison takes two pages. Idle answers have input and question 1.

Use the positive ring about 0. Let $D$ be one step from 1 in direction $-s$, namely 5 for positive parity and 7 otherwise. On receipt of the axial sign $z$, ask at the position $D+sz$ in ring steps. The control asks on $D$ regardless of the delivered sign. The supplied interface, probe resets and ordering are the same in both arms. No question at both $D$ settings is made.

## 2a · Observer measurements and effective fields

Use 128 releases per arm beginning at seeds 23,100,000 and 23,110,000 for directed and control. Advance the seed by one and use its residue modulo three as order. Repeat the first of each under all three orders. Check every answer and delivery by a second implementation. The aligned reference mean product is $g=1/\sqrt5$ with 5,120 paths per arm.

For the other comparisons use 10,240 triplets of pairs of signs per arm. Estimate five probabilities. The joint negative frequency on 00 should be $(1-g)^2/4$. For each direction let $r$ be the chance of a negative reply on $D$ and $l$ the chance that this occurs together with a positive axial reply. Predict $r=1/5,l=0$ for directed and $r=(1-g)/2,l=1/5$ for control.

Use two-sided Hoeffding radii $\sqrt{\log(480)/(2N)}$ for the probabilities and twice that for mean products. For a count of zero tighten the upper bound to $1-480^{-1/N}$. The 24 one-sided tails give simultaneous 95 percent coverage assuming independent ideal draws between matched pairs and releases, including fresh tickets on each repeated probe. After the sign adaptation the distribution of each triplet is independent of the opening parity. No independence between different statistics on one trial is required.

## 2b · Shared comparison

Both homes must recover the same counts from their own pages and direct copies. Ask if distant conditioning still leaves a valid single-home response vector of length at most one. For each direction this would require a double-negative probability on $DD$ of at least

$$
(1+g)r/2-g l-2g\sqrt{l(r-l)}.
$$

A common table of setting-independent local replies instead gives at most the joint negative probability on 00 plus the two leakage probabilities $l$. Use the lower endpoint for the positive linear term, upper endpoints for every cost, and bound $l(r-l)$ by $l_{\max}r_{\max}$. Require strict separation for both directed comparisons. The control should leave overlap. Failure leaves this test inconclusive.

A directed setting is deliberately chosen using a message. The test asks whether the resulting distributions admit a further joint interpretation. It cannot certify causal separation or a Bell experiment.
