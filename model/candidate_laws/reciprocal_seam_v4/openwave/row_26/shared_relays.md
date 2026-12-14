# Three relays on one set of clocks

**At least one of three paths must take 1.2 ticks or more each way if the appointments are stable and the average wait costs at most two ticks.** For fixed legs the lower bound is 1.25. The zero area offset under the [full source and pressure assumptions](dominant_rim.md) needs every one below 1.022. The colour comparisons alone do not measure the wait.

[Preparation](shared_relays.py) · [Receipt](shared_relays.json) · [Tests](test_shared_relays.py) · [Timing inequalities in Lean](SharedRelays.lean) · [Test without a delay budget](overlapping_balls.md)

## 1 · Verify the bridges

On Level 4 of release `20261203-electric-seams-v1`, seed 2026120113, use **291–290–481–483–480**. The archive supplies links with priorities 21,24,1,2, each a bridge in the entire enrolled graph. Simulate fresh preparations. A visits the first and third contacts, B the second and fourth. Each holder counts continuing records from release. The [registered priority](../../SPEC.md#which-clock-and-which-order) measures no duration.

* Level 4 manifest pin `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Give each holder a colour. Hold a spectator colour at 288 and a lower at each of 401 and 494, with other sites vacant. Set potentials 19,18,16,13,9,10,3 on 288,291,290,481,483,480,482 respectively, zero elsewhere. Each reading is origin minus destination potential. The outward sums give those charges in thirds. Every circuit sum vanishes. Path readings are 2,3,4,−1.
* Level 1 comparison 12–16–0–4–8, priorities 6,25,24,27, manifest pin `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The last two links lie on cycles of the larger graph. Use this path as a held-exterior extension. The replay verifies both deposited archives by SHA-256.
* All active labels have equal charge. The electric term gives one common phase per visit. The replay checks A and BA on the 243 five-holder columns and 27 on each isolated triple. In the middle triple the right contact goes first. The gates agree up to a fixed phase so colour probabilities transfer between these two preparations. Absolute energy and placement need their own calibrations.

## 2a · Keep all four contacts live

The [joint preparation](overlap_reference.md) reproduces the three local registers at every undisturbed stop. [Two repeats](live_source.md) predict three modular comparisons. [Contact-timed tags](live_prompt.md) reproduce the reciprocal indicators with a changed launch time in two directions where the old protocol fails. [Separated tags](live_lapse.md) test the clock intervals independently. Use fresh trials for the different measurements.

The [six replies](live_echo.md) first respond after five elapsed records on either preparation, with immediate replies or one visit of waiting. All direct neighbours first respond at the next record. A [single continuing schedule](continuing_relay.md) accommodates all fourteen tests in 40 counts, with one wait included in each reply. This avoids remounting for the timing comparison. Earlier tests alter subsequent probabilities. The sequence cannot certify an undisturbed mass distribution.

## 2b · What stable appointments would imply

Adopt the [flat timing interpretation](both_replies.md#2b--bound-a-delay-without-synchronizing-clock-origins) for three consecutive triples on the same path. Each needs stationary reciprocal radial flights of lengths d,e with L=d+e in common proper ticks. Require the same paths on direct and echo trials, no shortcut and store and forward at each relay. For each pair of replies cap the **mean** extra time before final rounding by c, including any scheduled wait. At c=2, physical arrivals in (4,5] require L>1.

Write p,q for the two elapsed intervals into the relay at the direct tests. The reverse tests on the same appointments take 2−p,2−q. The final relay transmission starts at least three records after the first receipt. Thus, for extra times h and j,

    d ≤ p ≤ 2−d,       3+p+d ≤ 2L+h,
    e ≤ q ≤ 2−e,       3+q+e ≤ 2L+j,       h+j ≤ 2c.

Adding gives p+q ≤ 3L+2c−6. Since (p−d)+(q−e) ≤ 2(L+c−3) with nonnegative terms and 2p ≤ 2+p−d, each interval is at most L+c−2.

Call the three lengths x,y,z. Each shared leg contributes opposite intervals into the two relays. With relative clock phase drift at most ε on changing trials, each such sum is at least 2−ε. Bound these four intervals above by the middle sum and one interval from each outside pair. Then

    14−4c−2ε ≤ x+3y+z.

At c=2, ε=0 some length reaches 6/5. Even allowing the lengths to change across trials, x,y,z<1.022 requires ε>.445 at c=2. With fixed legs and zero drift the two unshared intervals total at least x+z−y. Summing all six gives

    11−3c ≤ x+2y+z.

Thus some length reaches 5/4 at c=2. This second bound is sharp for these timing inequalities. Take every leg 5/8 and consecutive clock origin differences (−3,−1,1,3)/8. Each mean wait equals two and physical returns lie between 4.25 and 4.75. The receipt also checks aligned clocks with L=1.35 and separately retimed triples with L=1.001. The latter require .998 tick of relative phase change on shared links. These are synthetic timing controls.

**Limit.** With stable appointments, three lengths below 1.022 would require at least one mean wait above 2.2225, or above 2.304 for fixed legs. To use the [zero-offset upper bound](dominant_rim.md#eliminate-unknown-profiles) one must independently justify the lapse, source, radius, volume and pressure hypotheses on every tested region. Neither stable proper ticks nor the delay cap follows from the count record. A [star at 483](star_placement.md) tests common placement without fixing clock origins.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.shared_relays"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_shared_relays"
~~~
