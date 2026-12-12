# Independent check of the quiet receivers

**Verdict.** On the recorded sharp preparation, the quiet receivers
identify which end has the neutral partner on 463 of 481 distinct
strict contacts. The other 18 participate in nine independent binary
ambiguities. Nine additional endpoint readings suffice on this record.
The result locates the outcome of a formation. It establishes neither
motion of a neutral particle nor a bound on its mass.

I checked the mounted `20261203-electric-seams-v1` radius-7,904
manifest (`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`),
[extraction](../../../particles/observer_census/free_field/rest_term/extract.py),
geometry and public ledger pins. I replayed the two Collider comparisons,
the nine additions and four tests. [Quiet.lean](Quiet.lean) checks under
`lake env lean -DwarningAsError=true`. This verification uses the same
extracted patches and calibrated field law. These are simulated field
increments on archived openings.

## Different calculation

I recomputed the possible changes by integer matrix multiplication,
without calling the proposed decoder. For a patch let B have one
row per face. Its column for a seam carries +1 at the left face and
−1 at the right, omitting an exterior row. Put H equal to the least
common multiple of the corner counts K. Let M = Bᵀ diag(H/K) B.
For each strict seam the two permitted first-end answers are 0 and
−3. If q is the archived answer, reversing it adds −3−2q. Form a
column d from any subset of those flips, holding all quiet seams fixed.

With the area and time standards of the chart the change in the first
electric increment is −c M d, where c = 2/(3H). In the second increment
it is −2c M d + c² M² d. The first increment is compared on seams
between included faces, the second only on seams between inner faces.
Every neighbour of an inner face is included, so omitted rows affect
neither comparison. At a receiver on which the first difference vanishes
it suffices to check the M² term in the second. This method uses the
opening as an origin for a complete enumeration. The decoder itself
receives the witness readings before the opening is disclosed.

I tested 52,320 sharp assignments on the 425 patches with targets,
varying the outer strict outcomes even for the inner receiver test.
The 489 target mentions name 481 distinct contacts. I checked each
inferred end, each unconditional flag and each single-meter flag in
[the ledger](decisions.json). I also checked each surviving alternative
against [the second comparison](later.json).

| Scope | Determined at this opening | Determined for every assignment | One meter at this opening |
| --- | ---: | ---: | ---: |
| Interior quiet receivers | 455 | 444 | 453 |
| Wider quiet receivers | 459 | 447 | 454 |

Taking magnitudes gives the same two opening counts on these data.
The wider first comparison plus a second interior reading resolves four
more contacts. Admitting first readings from an uninvolved endpoint
whose peer participated elsewhere also gives 463. The two scopes answer
different apparatus questions.

## Why the nine additions are necessary here

For patches 18173605–18173624 and 19774995–19775041 the wider first
reading alone leaves **three** possible joint answers. Using the second
reading before predicting one member from the other matters. After it,
every residual pair has exactly two joint answers, differing in both
entries. For each of the nine pairs I verified that flipping those two
entries *alone* gives B d = 0, with both incident faces present for
each flipped seam. Extending d by zero therefore gives the same identity
on the full chart. This proves that the initially different electric
offset persists while all later electric increments and magnetic
readings agree. Measuring the absolute opening on a changed seam does
distinguish the alternatives.

The 18 contacts use 36 different owners. Every combination of these
nine flips is a legal sharp alternative under the stated independent
branch choices. There are 512 distinct target assignments with the
same increment records, so a decision tree using at most eight extra
binary readings fails on at least one. [The nine endpoint choices](complement.json)
separate them, and I checked the nine predictions against the other contact’s
first-end reading. This minimum is for exact recovery of this compatible
class, with the preparation, guard pattern and matched initial fields
supplied. It gives no universal count for other openings, unknown
background fields or different detectors.
