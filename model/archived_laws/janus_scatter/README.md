# Janus Scatter

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

A separate [echo experiment](echo_wave/README.md) asks how two ordinary comparisons could produce a wave. Its [return test](echo_wave/RETURN.md) recovers the contact chart from fresh answers. [Two phases](echo_wave/PHASE.md) distinguish different numbers of exchanges. The service and controller differ from the original experiment below.

**Can one opening still affect a fresh comparison at the last entry?** Yes, in this finite service. Change the split of one verdict into two pulses, leaving its product and request fixed. On 80 homes, home 0 can detect a change in the distribution of a later comparison from just three signed directions. The [calculation](SIGNAL.md) bounds the separation below by 0.00721 in total variation. With independent signs the same reading has separation below 0.000000021.

The [experiment](PLAN.md) also tested ordinary random openings. Given the starting pulse signs, observers predicted which way fresh replies would favour a route. The reader of those replies saw neither their pulse signs nor the routing decision. Both screens distinguished the specified rule from the two controls.

Janus Scatter is an experimental relative of [Janus Turn](../janus_turn/README.md). It uses classical communication. The effect comes from the way three tied comparisons change a later majority. The final OPH law remains open.

[Plan](PLAN.md) · [Local operation](law.py) · [Collider service](collider.mjs) · [Records and counts](results.json) · [Scorecard](SCORECARD.md)

## 1 · What changed

[Janus Turn](../janus_turn/README.md) writes a request and two signs per page. Their product is the verdict. At each active entry the home answers three arriving directions with two pages each. The independent-sign service loses almost all information about the opening in [late replies](../janus_turn/LOSS.md). The bound factors the replies into independent paths once the votes are given.

Keep the positive hand and require two things of the six second signs. Together they must convey the three incoming signs without error. Any two must remain independent and fair, conditional on those incoming signs, the current comparison route, requests and verdicts. The [capacity bound](CAPACITY.md) shows that six signs are necessary in this class and eight messages exhaust the available space. This uses a public sign that can vary independently of the signed direction. Affine dependence on each input direction alone cannot transmit an exact nonconstant label.

Start with the three second signs $u$ on the openings addressed to this home. Rotate the signs one step in the sense of their majority, sending $v_k=u_{k-\operatorname{sign}(\sum u)}$ to contact $k$. For input slot $i$ draw the first page’s second sign $a_i$ independently and fairly. Set the next page’s second sign to
$$
b_i=v_{i-\delta}a_{i+1}a_{i+2}.
$$
Use cyclic indices. Here $\delta$ is the comparison route, which sends the second page of pair $i$ to contact $i-\delta$. Set the first sign on each page so that the product still gives the comparison verdict. On the next entry the receiving home reads the sign addressed to it from the previous word by the same multiplication. A neighbour receives the **whole** previous word. A listener restricted to the two pages served directly on its contact could not do this.

This rotation is a design choice. Consider the class of local rules that rotate each triple one step in either sense, commute with cyclic relabelling and reverse the sense under a simultaneous reversal of the signs and contact order. There are two possibilities on mixed triples. The three triples with positive majority form one cyclic orbit, forcing a common rotation there. The reversal fixes the other orbit. Uniform triples are unchanged. We choose positive rotation on positive majority. The other choice is related by reversing the sign convention for this rotation.

Service, local votes, forwarding and the stop at coverage with one final receipt follow Janus Turn. The signs use only local draws and the received words. The [same induction on entries](../janus_turn/README.md) gives settlement and agreement for resolved draws. Each control uses the same tapes. One always rotates the signs positively. The other uses the original independent signs. The fixed rotation concerns sign transport alone. All three choose the comparison route by the same vote rule after the first active entry.

## 2a · What the readers distinguish

**Read the code.** Rotate backwards from the last authored words using only the contact chart. The [inverse](reader.py) recovers all 491,520 opening signs per screen for both reversible choices. Applying the majority inverse to the independent signs gave 246,379 errors on 20 homes and 246,096 on 80. Lossless recovery is built in. It costs three bits of conditional entropy per active word relative to independent signs.

**Look for local returns.** Each home compares an opening sign with the sign it receives later. With fair openings the [exact calculation](RETURNS.md) predicts no correlation through receipt four. It also distinguishes turns chosen by the local majority from independent fair turns on six-contact circuits. The table averages the product on the specified ordered contact pairs. The counts share openings and are descriptive.

| Homes | Receipt | Products | Predicted | Measured | Fixed rotation | Independent signs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 5 | 983,040 | 0.06250 | 0.06258 | 0.50003 | −0.00157 |
| 80 | 5 | 245,760 | 0.06250 | 0.05907 | 0.50004 | 0.00025 |
| 80 | 6 | 737,280 | 0.05469 | 0.05668 | 0.50045 | 0.00068 |

**Hide the code.** At the last active entry take each selected author’s three arriving directions and the three fresh first replies recorded by its neighbours. Give the [score](reader.py) only these six signed directions and the biases predicted from the opening signs under each rule. Hide the slot labels, route, votes, intervening words and all later pulse signs. The product of the three entering signs one entry earlier changes the [expected route](SIGNAL.md) from about 0.00267 to 0.09047 between the two product classes.

The table reports sums of natural log scores with a common term removed. Each generating rule had to beat both alternatives by at least $\ln240\approx5.481$. The [planned bound](PLAN.md) on any false threshold win among the twelve comparisons is 5 percent under ideal independent draws. Each row has 57,344 readings on 20 homes or 63,488 on 80.

| Homes | Generating rule | Independent score | Fixed score | Majority score |
| ---: | --- | ---: | ---: | ---: |
| 20 | Independent | 25.094 | −8.258 | −1.375 |
| 20 | Fixed | 21.005 | 37.165 | −3.308 |
| 20 | Majority | 24.066 | −1.626 | 53.748 |
| 80 | Independent | 23.754 | 2.625 | −7.908 |
| 80 | Fixed | 29.557 | 59.034 | −3.463 |
| 80 | Majority | 18.614 | −6.165 | 45.807 |

The narrowest win was 16.16. This distinguishes the specified conditional forecasts. A controller carrying the product independently and using it to bias a routing coin could match the same forecast.

## 2b · What the homes agree on

All homes match openings by origin and contents on the 20- and 80-home charts. Each pair of adjacent homes can match a word to the other’s receipt one entry later. At seed 32 on 80 homes place one negative opening sign among positive signs. From contact 0 of home 0 the sign visits homes 4, 12, 16, 8 and 0, returning at receipts 5 and 10. From contact 1 it visits homes 3, 1, 6, 7, 4 and 0, returning at 6 and 12. The all-positive control has no negative arrival. These paths follow the contact order under supplied preparations.

A [remote preparation](ORDER.md) reverses the order of two returns at home 0. The sign triples meet at home 16 and take different routes. The fixed rotation control leaves the order unchanged. A [test of 238 preparations](SOURCE.md) identifies the selected remote sign from the order of local arrivals alone. With receipt indices all four launch choices together identify 22 preparations uniquely.

The returns count exchanges. A rule in which every comparison takes the same duration and one with longer waits at particular homes can leave these books identical. Independent clocks, physical ranges, propagation in a reconstructed field and stable particle identity are open.

## Which patterns move?

A [pair of signs](motion/README.md) entering home 0 together meets at home 4 on the last receipt. With a known turn, each group of 40 homes identifies any opening of at most two negatives from five receipts of local products alone. With the turn hidden, both groups still predict that meeting but can disagree about its origin.

On an [unlimited regular chart](motion/REGULAR.md), six negatives suffice for sustained translation and every smaller finite group returns in place. This is a calculation of the same sign operation. The settled spheres have corners and a stop. They do not test indefinite motion.

What must change for a lone sign to travel? [Nine possible turns](motion/CLASS.md) all fail on the regular chart. Keeping one extra distinction in the existing pulses forces an alternating turn for isolated motion under the stated constraints. In the [alternating control](alternating/README.md) one sign reached nine links in 480 of 480 launches on 80 homes. Two groups each predicted the last six arrivals from the first six. The control spends one fresh mask choice per passage.

## What independent groups can infer

The [input axis](AXIS.md) can remain visible in a later reply even when every first verdict has the same probabilities. Changing the second verdict alone cannot remove that effect.

* Two [disjoint groups](PANELS.md) can locate three later reports and often predict a varying counter without seeing its owner's book. The reports fix receipt order. They do not calibrate elapsed time.
* Some openings are [indistinguishable](BLIND.md) to readers limited to signs addressed to them. Two groups outside the hidden contacts still [distinguish four common preparations](PHASE.md) using the directions in fresh answers.
* The [entropy of the restricted records](INFORMATION.md) follows by counting compatible histories. On 20 homes one change of preparation gives [opposite entropy derivatives](RESPONSE.md) for the two groups.
* A peer can repeat a transmitted verdict perfectly. The [second reply](SHARP.md) excludes interpreting that repeat as direct Lüders transfer of the same linear port effects. The peer uses the received answer as a new input.

## What changes under the two repairs?

The [Reset and Routed controls](repair/README.md) separate two effects of passing answers to a peer. Both remove the change after a certain repeat. Only Routed also makes opposite lotteries on different axes interchangeable in the new words. With a specified comparison and a missing signed contrast, a [weighted entropy minimum](repair/PROJECTION.md) selects its fresh word probabilities.

In Routed the [whole-screen memory bound](repair/MEMORY.md) leaves less than 0.009 bit about the opening directions in fresh answers from entry 3 onward on 80 homes. This excludes copies and messages stored in the separate sign labels. Those labels still affect new directions. With the delivered opening signs two groups together identify the correct entry in 2,342 of 2,560 comparisons. The experiment measures position in a sequence. Physical clock calibration remains open.

## Replay

Set `KERNEL` to the [Collider kernel directory](https://github.com/muellerberndt/large-defect-collider/tree/90b2466781e78db6ae7ede7be553e1c8151d2940/docs/kernel). The [extension](collider.mjs) uses the [Turn service](../janus_turn/collider.mjs) and its [verified kernels](../janus/pinned.mjs). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter
d=model/archived_laws/janus_scatter
out=$(mktemp -d)
python -m "$m.trial" "$KERNEL" > "$out/results.json"
python -m "$m.replay"
python -m pytest -q "$d"
~~~

The [release file](results.json) gives seeds, counts, paths, scores and SHA-256 digests of the full books including deliveries. Compare counts and digests exactly and allow rounding in the scores. The [trial](trial.py) checks the marked releases and both ends of each series on three Python ready orders. The [full replay](replay.py) checks all series digests with the Python implementation, cycling ready orders by seed. The 30,720 ordinary settlements use 10,240 distinct bookings across the two charts, shared by the three arms.
