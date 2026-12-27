# Can a returned sign predict a fresh reply?

**Janus Scatter · Before the releases.** On [Janus Turn](../janus_turn/README.md) even pooling all late replies tells almost nothing about a particular opening when earlier words and copies are hidden. The [bound](../janus_turn/LOSS.md) uses independence across the three pairs. Change only how the two pulses that give a verdict share their signs across pairs. Require lossless recovery of three contact signs in a fresh word, while every two pages have their old marginal law given the entering directions and route. The final law remains open.

## 1 · Substrate

Use Janus Turn’s positive hand, with its vote, tie rule, fixed draw layout, pulse service, contact order, forwarding and stop intact. At entry one take $u_k$ from the second sign $y$ of the opening addressed to this home on contact $k$. At later entries read the sign addressed to it from the previous word by the inverse of the following encoding. All indices are modulo three.

* Send $v_k=u_{k-d}$ on contact $k$, where $d$ is the sign of the sum of the three entering signs. This rotation preserves the majority and is invertible. It can differ from the actual comparison route $\delta$.
* For comparison pair $i$ call the second signs on its first and second pages $a_i,b_i$. Keep the independent fair $a_i$. Use $b_i=v_{i-\delta}a_{i+1}a_{i+2}$ instead of the independent second-page draw. The signs in a page remain $x=yw,y$ for the verdict $w$ of the comparison. Discard unused draws. Retain the original rule for the first route. All later routes use the actual votes including the new tie signs.

Verify that the last authored words alone recover all opening second signs backwards under this rule. Use no prior words, addresses of origins in forwarded copies or simulator variables in the inverse. Check all contacts at every entry separately. Reproduce complete books independently. The independent-sign control is the original Janus Turn. A second control always sets $d=+1$ for sign transport, leaving the vote route untouched.

## 2a · Observer measurements

**Returns.** Use independent ordinary openings. For every home compare its three opening $y$ signs to the incoming signs at receipts one through six in all nine ordered pairs of slots. Use the exact correlations under uniform openings. Before receipt five they vanish. At receipt five the only nonzero correlations are $1/16$, on the 120 directed pentagon returns. At receipt six on 80 homes expect $7/128$ on the 360 directed hexagon returns and zero elsewhere. All vanish then on 20 homes. Report counts and signed sums in each class. Compare constant routing and independent fair rotations. These comparisons concern the joint signs that the construction protects. They are descriptive and share homes and openings.

**A reading outside the code.** At the last active entry $r$ use the same [masked detector](../janus_turn/PLAN.md) as in Janus Turn. This is entry 5 on 20 homes and 11 on 80. For each member of the greedy nonadjacent panel including home 0, the detector sees just the three arriving signed directions and the three first replies in service contact order. These are authored at $r-1,r$ respectively. It sees neither individual pulse signs nor the routing decision. No previous votes or forwarded pages enter the detector.

Make three predictions. For the two scattering rules predict $U$, the product of the three entering signs **at entry $r-1$**, solely from the original opening signs by advancing each rule on the contact lists. The independent-sign control makes no use of those signs. The opening and contact lists are preparation information. Each home has received every opening by the end. Score the final readings after settlement.

For the independent rule set $m=M$ where $M=(3\eta-\eta^3)/2$ and $\eta=\sqrt5/72$. For either scattering rule use $m=M-32U/729$. Each of three vote ties has probability $4/9$. Only the triple tie changes the expected majority, by minus half of $(4/9)^3 U$. Use the unchanged [likelihood contrast](../janus_turn/reader.py) $X$ on the six signed directions. Add $\log(1+mX)$ for each prediction. Compare each generating rule to both rivals. Require the total score to win by $\ln240$ against each rival separately. Keep every failure.

Condition on the openings and all choices through $r-2$, then the choices of authors outside the panel at $r-1$. The panel inputs at $r$ are fixed. The previous votes inside the panel depend on independent fresh choices with the specified majority means. Current first replies depend on those routes and the incoming directions. The three conditional likelihoods therefore share the same factor. Under the generating rule each rival likelihood ratio has expectation one. Across the two screens, three arms and two rivals the chance of any rival winning by that threshold is at most $12/240$ for ideal draws. No independence across matched arms is required.

## Releases and scope

Use 8,192 ordinary bookings on 20 homes starting at seed 44190000 and 2,048 on 80 starting at 44200000, consecutive on each screen. Match all three arms. Check the first and last bookings in each series in three independent Python ready orders. Store SHA-256 digests of the full books. Replay the independent-sign arm by Janus Turn.

Separately, set all opening $y$ signs positive except one negative at home 0, contact 0 or 1, on 80 homes at seed 32. Compare the predicted routes of a lone sign with all receipts and repeat with no negative sign. These are supplied preparations. Distinguish a scheduled return of the encoded sign from any change in fresh verdicts.

**2b · Shared records.** Match words and receipts on each directed contact. Report returns by local entry. The test supplies no unit of elapsed time, physical range, particle or curvature.
