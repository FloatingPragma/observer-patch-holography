# Every weighted menu facet in Cao’s family admits a finite process violation

**Partial answer to [Physics Commons PC-091397](https://github.com/OpenRSI-Foundation/physics-commons/issues/13863).** Every facet in [Cao, Theorem 1](https://github.com/gitchw/physics-commons-contributions/blob/bc6f05a0b0d30c490ff2bd5c8a9fc9d2c2dfc936/pc91397/proof.md) admits a finite process violation. This includes all allowed positive weights, one-way choices and leaves on either side. Other forms of the tight causal inequality in the general question remain outside this theorem.

Alice and Bob can compare their registered answers without a shared clock. In the [worked example](#a-check-on-441-conditional-tables) any lottery over who went first has loss at least 21. The proposed process gives less than 19.63. The test uses the full conditional table, including both parties’ choices, over the same trials. It assumes the finite quantum instruments of the question. It makes no claim that a repair law produces those instruments.

## Settings and payments

Alice's menu at x contains at least two distinct Bob settings. Bob has the analogous choices at y. Give each vertex u a positive weight p(u) with the same total S on either side. A party pays its own weight if it names the actual remote setting. Sum the expected **larger** payment over all pairs of settings to obtain F. Every mixture of causal orders obeys F ≥ S. The first party alone pays S in total by marginal independence.

Join x and y if they can name each other and have the same weight. Cao proves that the graph inequality is a facet precisely when this graph is connected or has two components with nonzero imbalances of party counts of opposite signs. In particular there is at most one isolated vertex. Take a maximal matching. If there is an isolate, first match one of its menu targets to a graph neighbour of that target, then extend greedily. Such a neighbour exists since there are at least four vertices. Every unmatched vertex now has at least one matched menu target.

At matched settings always name the partner. Let H sum the matched weights once per pair. The unmatched weight on each side is D = S − H. If D = 0 this gives a local deterministic saturator, so [Yu §§3 and 4.3](https://github.com/hmyuuu/OP/blob/63abf921fa599d45a8c69017823810c09f0e8b6f/problems/op-0091-tight-bipartite-causal-inequalities/proof.md) applies. Assume D > 0.

At each unmatched setting select two possible answers. Choose two matched targets when available. Otherwise choose the sole matched target m(u) and one unmatched target f(u). Call these latter settings weak and draw the arrow u → f(u). All arrows run between unmatched settings. Each vertex has at most one outgoing arrow.

## Sending and receiving at the same setting

On each side assign settings signed coordinate labels, initially distinct positive unit vectors. We will occasionally give a setting the negative of another's vector. A class consists of settings with the same coordinate, disregarding sign. Write the Alice labels as v(x) and the Bob labels as w(y).

Each unmatched setting will use the labels of its two targets for discrimination, except in an indicated case where a weak setting uses only its matched target's label. In that case **both answers are still available**. A matched setting needs no discrimination.

For every pair of coordinate classes prescribe a bit c. Require c = 0 when an Alice receiver uses a Bob label from that class pair and c = 1 when a Bob receiver uses an Alice label there. The constructions below ensure no conflict. Choose either value on any unconstrained pair.

Take Alice's input to have one qubit per Bob coordinate, and Bob's input one per Alice coordinate. For each coordinate a use the real symmetric generator with Z on positions before a, X on a, and identity thereafter. These are traceless anticommuting involutions. Write A(w), B(v) for linear combinations on the respective inputs. Each squares to the squared Euclidean norm times identity, and normalized pair traces are dot products.

For Alice setting x let J(x) be the product of single-qubit Z operators on the Bob coordinates with bit 1 in her row. For Bob setting y let K(y) be the product on the Alice coordinates with bit 0 in his column. An empty product is identity. Thus J(x) commutes with A(w(y)) for c = 0 and anticommutes for c = 1. K(y) commutes with B(v(x)) for c = 1 and anticommutes for c = 0. The signs of the labels do not change these relations.

Use output registers (x,z) and (y,s), with z and s signs. In the joint output basis use a diagonal process with input blocks

    W[x,z,y,s] = [I + (z J(x) ⊗ B(v(x)) + s A(w(y)) ⊗ K(y))/√2] / (d_A d_B).

The two tensor terms anticommute at **every** pair of output indices, including unused pairs. Exactly one input factor commutes while the other anticommutes. Both terms square to identity, so the blocks are positive. Each has trace one. Tracing out both Bob wires removes dependence on Alice's output since B(v(x)) is traceless. Similarly tracing out Alice removes dependence on Bob's output by tracelessness of A(w(y)). Each term omits one output. This proves all three process equalities and the trace normalization.

Alice measures J(x) to set z. For the first of her two replies use the effect

    E = (I − A(q/‖q‖))/2,

where q is the first target label minus the second. When the weak receiver uses only the matched label take the matched answer first and q equal to its label. Use the complementary effect for the other answer. For a fixed reply use identity. By construction the effects commute with J(x). The Choi operator for each answer is the sum over z of its effect times (I + z J(x))/2, tensored with the projector onto output (x,z). Every term is positive and the output partial traces sum to identity. Unused answers have zero operators. Bob uses the same prescription with K and B.

For each fixed x, summing Alice's reported answers leaves the sign effects (I + z J(x))/2. Their sum is identity and their signed sum is J(x). Contracting Alice's side therefore leaves Bob the marginal (I + B(v(x))/√2)/d_B independent of his own output. The reverse term vanishes by the trace of A(w(y)). The same calculation gives Alice (I + A(w(y))/√2)/d_A. No independence of the answers is required.

At each unmatched setting the sum of probabilities of naming the actual target, over the two relevant pairs, is

    1 − d(u)/(2√2).

Here d(u) is the distance between labels when using both. If only the matched label is used, the other label is orthogonal in our construction, giving d(u) = 1 by the same dot-product calculation. Matched partners pay together. Elsewhere bound the larger payment by the sum. Consequently

    F ≤ H + 2D − (Σ_unmatched p(u)d(u))/(2√2).

The baseline d = √2 everywhere gives S. We need a strict increase in the weighted sum of distances.

## Choosing the signs without a conflict

**1. There is at least one reciprocal pair of arrows.** The pairs are disjoint. Interchange the parties if necessary so the total Alice weight a in these pairs is at most the total Bob weight b in them. Make label changes on the Alice side only. For every reciprocal pair x ↔ y give x the negative of the label of Bob y's matched target m(y). Have x use only its matched target's label. All other receivers use both labels.

Every nonsingleton Alice class now consists of a matched setting and one or more of those x. The latter only need discrimination against matched Bob settings, which never request a bit themselves. All Bob classes are singletons. Thus on these Alice classes set c = 0 against matched Bob and c = 1 against unmatched Bob. A remaining Alice singleton has no reciprocal arrow, so its requirements cannot conflict with Bob's either.

Each x in a pair gets d = 1 and its paired y gets d = 2. Every other receiver gets at least √2. Indeed every selected pair uses two distinct matched coordinates or a matched coordinate and an unmatched one, which after the change can only coincide with **opposite** signs. The total gain is at least

    (2 − √2)b − (√2 − 1)a ≥ (3 − 2√2)b > 0.

This comparison is between sums of setting weights on the two sides. It requires no restriction on the weight ratio in any pair.

**2. No reciprocal arrows and some unmatched receiver has two matched targets.** Give its second target the negative of the first one's label. Both settings in the resulting class are fixed senders, so no conflict occurs. The chosen receiver gains distance 2 and every other receiver gets at least √2.

**3. No reciprocal arrows and every unmatched receiver is weak.** For each unmatched Alice x collect the Bob settings y with f(y) = x. If some such y has m(y) different from m(f(x)), give x the negative of the label of m(y). All receivers use both targets. In the merged class x requires c = 0 at m(x) and f(x). Bob m(x) is fixed. Bob f(x) names neither member of the merged class, by nonreciprocity and the displayed inequality of matched targets. Thus there is no conflict. Bob y gains distance 2 and no receiver loses.

Otherwise every arrow y → x from Bob satisfies m(y) = m(f(x)). For every x with incoming arrows give it the negative of the label of that common matched Alice setting. Let all unmatched Alice settings use only their matched label. The bit assignment in case 1 works even on singleton classes. Every unmatched Bob gets d = 2, and each unmatched Alice gets d = 1. The weighted sum is 3D > 2√2 D.

This completes the proof. The process allows a different sign observable at each setting so both parties can transmit their labels while discriminating the required targets. These are supplied quantum instruments for the table comparison. The argument establishes no microscopic implementation of them.

**How much error can observers tolerate?** When D is positive, each case beats the weighted distance baseline by at least (3 − 2√2) times the least unmatched weight. In the first case b contains at least one such weight. In each other case the gain is at least (2 − √2) times that weight or (3 − 2√2)D. Divide this minimum gain by 2√2 to bound the loss margin from below. Total variation error ε(x,y) in one normalized conditional table changes its contribution by at most max(p(x),p(y)) ε(x,y). If the sum of these error allowances is smaller than the margin, observers can still rule out every setting-independent lottery over the two orders.

## A family outside the earlier matching test

Start with the points and tests of [Cao §5](https://github.com/gitchw/physics-commons-contributions/blob/bc6f05a0b0d30c490ff2bd5c8a9fc9d2c2dfc936/pc91397/proof.md). On each side use m points, three separate tests for each unordered pair of opposite points, and r leaves, with m and r at least three. Use unit weights.

* Each test can name either endpoint. Each point can name every opposite incident test.
* Each point zero can also name the opposite point zero and every opposite leaf.
* Leaf i can name the opposite point zero or one opposite leaf. Alice's leaf i names leaf i. Bob's leaf i names leaf i+1 modulo r.

The equal-weight mutual graph is connected. Each leaf has degree one. At most one leaf per side can be matched. In each orientation at least r−2 leaves are unmatched and lack two matched targets, even allowing their one-way choices. Thus [Cao's matching hypothesis](https://github.com/OpenRSI-Foundation/physics-commons/issues/16544) fails in both directions. For the [two-message test of Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/13894), two points sharing a message have three common tests, at least one named by neither point. At that test a single reply must name one of them, incurring a second payment without a first. This rules out the required cover in both directions. This comparison concerns the stated sufficient criteria.

## A check on 441 conditional tables

For m = 3 and r = 9 there are 21 settings per side. Use the [explicit construction](example.py) with input dimension four and output dimension 42 on each side. Pair each point with a distinct incident test on the opposite side, in both directions, for six matched pairs. The unpaired tests name their two points. At leaves take the point first. Alice's leaves discriminate using only that point. Bob's leaves discriminate using both labels.

Use the real Pauli strings XI, ZX and ZZ as the coordinate generators, writing tensor products by concatenation. Use XI, −XI and ZX for the three points on either side. Give Alice's tests XI and her leaves −XI. Give Bob's tests and leaves ZZ. Take J = IX everywhere, K = ZZ on Bob's points and K = II elsewhere. Directly, J commutes with the labels of Bob's points and anticommutes with his other labels. K on a point anticommutes with all of Alice's labels. This realizes the required signs with fewer dimensions. Alice's tests discriminate between point labels, which commute with J. Her leaves only use the first point. Bob's variable settings all use identity K.

Of the twelve unmatched tests, four see distance 2 and eight see √2. The nine leaves per side contribute 9 and 18 respectively. Simultaneous payment occurs only on matched pairs. Thus F = 32 − 35√2/4, about 19.626, strictly below 21. Removing Alice's signal alone gives 34 − 13√2/4. Removing Bob's alone gives 34 − 11√2/2. Removing both gives 36. All three controls respect the causal bound.

**Proposal for the observers.** Register both settings and both reported answers on every trial. Fix a permitted fallback answer locally before data collection for any loss or fault, and report those rates separately. No selection on success is allowed in the comparison. A total variation error at most 1/400 on each normalized menu table changes F by at most 441/400 because each loss lies in [0,1]. Even that change leaves a violation. This is an error budget for conditional probabilities. Turning samples into simultaneous confidence bounds needs a sampling model. No such records of a physical violation are claimed here.

* Run **python3 -IBS example.py** to check the graph, all commutation signs, positive projectors and their sums. The reader contracts the sign-resolved Choi terms in exact arithmetic for every setting pair and checks normalization, positivity, loss and the controls.
* Run **python3 -IBS signed_arrows.py** for a separate check on the construction. With two matched and two unmatched settings per side it tests every reduced two-target selection and nine splits of unmatched weight four into positive integers on each side. All 5,625 tests pass, including cases outside the facet assumptions. The proof above covers arbitrary sizes.
