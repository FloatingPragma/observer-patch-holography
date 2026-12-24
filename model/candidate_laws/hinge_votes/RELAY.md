# Can separate observers time the wave behind the first arrival?

[Plan](RELAY_PLAN.md) · [Reader](relay.py) · [Releases](relay_trial.py) · [Pulse measurements](relays.json) · [Transfer across levels](cone.py) · [Checks](test_relay.py)

**On Hinge Votes two distant clocks place all 72 shuffled records. A third group predicts the 216 withheld words.** At the centre the [local phase reader](CONTACT.md) alone recognizes only 24 of those records. At the first two positions of each pulse window at least one lane still follows the quiet pattern. Each later reading in that window has lost all three quiet lanes. Observers can follow the later response even when no incoming lane is still quiet.

This gives positions in a calibrated sequence of comparisons. The [ambiguity between travel and local delay](CONTACT.md) remains. Neither elapsed proper time nor a mass has been measured. Hinge Votes is a candidate. The final law remains open.

## 1 · What is prepared

Use the [same repair](README.md) on complete spheres. On Level 3 use centre 63, radius 10, seed 14130415 and $h=2$. On Level 4 use centre 192, radius 16, seed 14130416 and $h=4$. Use root zero, chart turn zero and colour one. The controller supplies the paths, contacts, cyclic order and preparation correspondence. At each level run a pilot, a quiet opening and six switches. On each [positive bearing](RAYS.md) move the switch from $h+2$ to $h+4$ contacts away in separate releases. Verify the first signs and launch magnitudes. Evolve every home for $3h+3$ groups with 112 fractional bits and the independent execution check. Use 48 fractional bits at each receiver after exact initial calibration.

The [receipts](relays.json) list the selected homes, seeds and execution digests. For the switch at 200 on Level 4 the paths to 192 are

* $290,291,288,16,192$,
* $108,97,99,96,192$,
* $111,110,98,193,195,192$.

The paths share only the receiver. They evolve on the same sphere and exchange influences through the rest of the network. The path choice keeps their starting homes quiet long enough to make the comparisons. The first two paths assign positions. The third forecasts the hidden incoming lane.

## 2a and 2b · The comparison

1. At the outer home on each path, take one spare lane. Calibrate from the first two groups. Require agreement of its sum and difference positions. Check all lanes against the quiet pattern and stop this clock at its first discrepancy.
2. Each home along a path uses its own received words in local order to reconstruct outgoing words. The first magnitudes give the launch triple. The [local reflection](CONTACT.md) then determines the reply and the retained pair after each receipt. Keep the association of the incoming and outgoing triple at that event. Shuffle those associations independently at every relay.
3. Match each predicted triple to the next home's received triples by content. Reject multiple matches in either direction. A packet outside the available records can remain unmatched. No relay transmits its local index. On the quiet run use the first two matches at the centre to determine a positive affine transfer for each outer clock. All 120 further quiet comparisons agree. The fitted rates are one and the offsets equal the numbers of contacts on the paths. Freeze those transfers.
4. On each switched run withhold the centre's order and its entire third incoming lane. Apply the first two transfers independently. They must identify the same shuffled record. The third path supplies three predicted words at the same transferred position without receiving the centre's book. Find the first change from the quiet prediction in the common window. Use $2h$ consecutive positions from that alarm. Only after matching and forecasting the response moments check the order, switch distance and withheld words.
5. For each forecast remove every relay record at the target position and later, shuffle again and repeat the third prediction. Each answer survives removal of potential feedback. Swapping the final two attachments on one timing lane causes disagreement. Reducing the packet identifier to a single sign leaves ties.

These are forecasts given the other observers' actual histories. The last relay on the third path observes the inputs to the very reflection that produces the withheld packet. Its successful prediction tests that reflection and the event match. The group structure of the law explains the regular transfer. The unperturbed references and the transferred clocks could share an unobserved change of physical rate.

### Error control

For any received word the half bin is $\epsilon=2^{-49}$. The execution enclosures give unambiguous detector bins. Start with exact retained words. If their Euclidean error is at most $e$, the nine new inputs add at most $3\epsilon$. The [reflection bound](../hinge_ratio/PATCH.md) multiplies the total by at most $5/2$. Rounding the six retained words costs less than $3\epsilon$. Therefore iterate

$$
e_0=0,\qquad e_{k+1}=\tfrac52(e_k+3\epsilon)+3\epsilon.
$$

Use $e_{15}+\epsilon<1.16\cdot10^{-8}$ for every component of every content match. A match passes a label only. Each relay uses its own measurements for calculation, so the numerical error of the preceding predicted triple does not accumulate along the path. The estimate assumes correct addresses and initial calibration. The [checks](test_relay.py) reject ambiguous matches.

## 2a · Timing the two parts of the response

At a matched position subtract the centre's quiet prediction. Write $w_1,w_2,w_3$ for the three corner changes on one lane. Sum the following weights over the three lanes separately for each position.

$$
S=(w_1+w_2+w_3)^2,\qquad D=\sum_{i<j}(w_i-w_j)^2 .
$$

These weights are three times the respective squared lengths of the orthogonal sum and difference projections. A common positive gain drops out of a centroid. The detector assumes fixed gain within a window. For $X=S,D$ use $\mu_X=\sum tX_t/\sum X_t$ with $t$ measured from the first alarm. A common shift of the two centroids plus fixed channel lags requires

$$
(\mu_D-\mu_S)_{\rm far}-(\mu_D-\mu_S)_{\rm near}=0 .
$$

The [calculation](centroid.py) bounds each linear combination by the sum of its word errors before squaring. It bounds numerator and denominator separately, rejecting any denominator whose lower bound vanishes. It predicts the moments with two visible lanes and the forecast error for the third. The measured intervals using all three lanes lie inside the prediction intervals. The file reports outward bounds in millionths of a position, first for four groups and then, on Level 4, for eight.

| Level | Near to far switch | Four positions | Eight positions |
| --- | --- | ---: | ---: |
| 3 | 7 to 73 | −1.859147 | |
| 3 | 23 to 329 | −1.261890 | |
| 3 | 39 to 153 | −0.000586 | |
| 4 | 200 to 228 | +0.415864 | −0.216816 |
| 4 | 297 to 296 | −0.081449 | +0.165342 |
| 4 | 103 to 120 | −0.035629 | +0.022093 |

All measured differences from zero in the table have interval half widths of at most 0.000002. Each Level 4 value changes sign when the window doubles. The sign compares **changes of the lag with placement**. It need not describe the ordering of the channels at either fixed placement. The finite centroids fail the common-shift condition. The observation window cuts the pulse, and interference and local storage can alter its shape. This test supplies no stable velocity, total energy or dispersion law.

## What repeats on a larger sphere?

The response at six contacts in the shorter windows agrees at both levels for each matched bearing. The [follow-up](RELAY_PLAN.md) moves the switch off those axes. Use chart address $(2,1)$, home 72 on Level 3 and home 109 on Level 4. Use new seeds 14130417 and 14130418. The first centre has turn zero and colour one. The second has turn one and colour zero. Each preparation includes a quiet control.

Give the [reader](cone.py) the two centre addresses, the cyclic contact tables, the Level 3 records and the first nine words at the Level 4 centre. Only one rotation matches. Continue it through each shared contact, checking agreement whenever two paths meet. No other large-sphere word fixes the correspondence. The [comparison](cone.json) gives the following results on **each** release.

* All 4,536 withheld words agree in the cone $r+t\le10$, where $r$ counts contacts from the centre and $t$ starts at one. This includes 136 homes. Comparing the switched and quiet releases, 643 of the words at 39 homes change. At the disturbed centre the wrong rotations each miss 89 of 90 words through group ten. Using the quiet opening instead misses 39.
* At $r+t=11$ for the same homes, 585 of 1,224 predictions disagree. The execution bounds and the detector comparison agree on which words differ.

The transfer inside the cone has a local explanation. The controller prepares the same marked corners and settled signs on corresponding interior contacts. A cyclic rotation carries the launch and the retained turn to the corresponding ones. At each reflection the local square and the permutation of the contacted corners commute with the correspondence. One delivery consumes at most one contact of the common neighbourhood. Induction therefore gives the same reports through the stated cone, including the nonlinear response. The exterior first has an opportunity to matter at the next group. This supplies no relation between physical length units on different spheres.

## Replay

~~~sh
python -m model.candidate_laws.hinge_votes.relay_trial
python -m model.candidate_laws.hinge_votes.cone
python -m pytest -q model/candidate_laws/hinge_votes/test_relay.py
~~~

Compare the parsed outputs with [relays.json](relays.json) and [cone.json](cone.json).
