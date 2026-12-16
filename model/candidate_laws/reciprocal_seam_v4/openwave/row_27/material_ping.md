# Where a pulse meets a moving charge

**On the same release as the [first push](../row_26/first_push.md), the colour pulse itself gives a return tied to a moving lower.** Keeping sender 1937 and all contacts fixed, moving the initial lower one cell nearer advances the first paired return from seven to five sender counts. An ordinary first hit at a fixed holder misses the change. The paired return divided by a second frequency predicts the lower occupancy on an unmeasured run.

[Recorded probabilities](material_ping.json) · [Replay](material_ping.py) · [Full-generator checks](test_material_ping.py)

## 2a · What to read

Use Level 4 of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. These are simulated follow-ups on the registered contacts. From left to right the E guide is

    1939 1937 1948 1942 1943 1941 1949 1946 1969 1980 1974
       0    1    2    3    4    5    6    7    8    9   10

Use rightward flux +2 before the lower 5 and −2 after it. D runs along 1207,1204,1192,1236 with zero flux. The receipt gives the fixed exterior with parked lowers at 0–3 and a positive at 4. On E and D alternate A (even left endpoint) and B (odd). With the [flat electric price](../../SPEC.md), every active turn up to a common phase is
\(a I+bS\), \(a=(1-i)/2,\ b=(1+i)/2\).

Use the [single-stop pulse](../row_26/single_stop.md) with width 1/960 and N=960. The only nonzero tap is at 360. With \(B_0=\pi g_{360}^2\), the occupied branch has weight \(B_0/(1+B_0)\). Its E mark 2 is symmetric on the two holders ending at \(s=9-2d\), and D carries the companion. The lower starts symmetric on 8,9. Other E letters are 1. After A, 2 is at s with probability \(p=B_0/[2(1+B_0)]=.05672549\). More generally let L,R be the normalized lower amplitudes on 8,9 after A, including their matching electric records. The blank contributes zero to every tagged count. D can be summed out because both paths continue independently and D is unread.

Set the sender's count zero **just after A**. On fresh copies for each h, count continuing writes including waits. After write h, read the ordered letters on the just-served pair \((s+h-1,s+h)\). Use the same trial to check for 2 back at s at count \(2h-1\). All active pairs can record their letters at the chosen stop and match logs afterwards. Keep every attempt. Scan h from one, without using the lower's placement to set a receiver. The repeated schedule, local readouts, matched records and preparation are supplied. There is no handoff and no measurement before the encounter.

* Let \(G_h\) count a 2 on the left and its return. Let \(R_h\) additionally require 5 on the right at the encounter.
* Let \(P_h\) be the probability that the lower is at \(s+h\) one write **before** the encounter on unmonitored copies. Then
\[
 G_h=p\,2^{1-2h},\qquad R_h=G_h P_h .
\]

To leave 2 on the left it must move right on all \(h-1\) opening turns and stay on turn h. A mark starting at \(s-1\) cannot get to either input of the last pair in time. The lower's tested input on the right faces away on the preceding turn. Its backward cone before the encounter misses the advancing marker path. Each forced move of the unique 2 is a scaled isometry on all remaining letters, with squared scale 1/2. Thus the path test cannot bias that lower probability on this product preparation. After receipt the earliest return requires another \(h-1\) consecutive swaps, again with squared scale 1/2 each. In contrast, the probability of 2 reaching the right slot at h is simply \(p\,2^{-h}\) for every lower preparation here.

## 2b · Timing, controls and limits

For \(h<d\) there is no meeting. At \(h=d\) the lower must come from 8 by \(d-1\) leftward swaps. Thus \(P_d=2^{1-d}|L|^2\), and \(R_d=p\,2^{2-3d}|L|^2\). For the symmetric pair these are the all-attempt rates.

| d | Sender | Meeting write | Home write | Paired return |
|---:|---:|---:|---:|---:|
| 1 | 1946 | 1 | 1 | .014181372 |
| 2 | 1941 | 2 | 3 | .001772671 |
| 3 | 1942 | 3 | 5 | .000221584 |
| 4 | 1937 | 4 | 7 | .000027698 |

At one the record is a contact only. At the other three settings the marker left home. In particular d=2 remains detectable when the symmetric leading position contrast cancels. A threshold of .00001 with simultaneous absolute errors below .000005 on paired rates separates all four onsets. With error at most ε on both rates the ratio error is at most \(2\epsilon/(G_h-\epsilon)\) for \(\epsilon<G_h\). A common retention cancels, unlike selective loss of reports involving 5.

**A phase can fake the range.** Moving the symmetric lower to 6,7 at fixed s=1 gives the five-count return. Changing its pre-A amplitudes to \((1,i)/\sqrt2\) leaves its initial position frequencies unchanged but makes L zero. The first paired return is now at seven with exactly the same rate as the farther pair prepared with \((1,-i)/\sqrt2\). On a separate preparation reverse the sign on the right component before A. This exchanges the two post-A probabilities, so equal pooling restores the table for any initial phase on a single cell. This check requires control of the preparation. A single onset does not identify an arbitrary moving packet.

**A separate marker.** Interchanging 2 and 3 only at s at the send and reading 3 gives the same table. For arbitrary 1,2 spectators and a single lower, use the [fair choice](../row_26/fair_markers.md) of which colour to interchange with an initially absent 3. Then the paired rate is \(2^{-2h}P_h\). The two possible successful relabellings sum to the identity on a positive sender, before the lottery factor 1/2. A lower initially at s cannot reach \(s+h\) by \(h-1\), so the omitted sector contributes zero, including cross terms. The tests compare all lower columns and coherences on the all-1 background against unprobed surveys.

The path argument extends in either orientation on any sufficiently long aligned alternating guide with the same turns and price, including sites inside a longer guide. It counts actual intervening visits. An aligned effective sweep on a [different compiled schedule](../rest_reference/passage.md) needs its own conversion and guards. The result locates a meeting by matched records and predicts an unprobed occupancy. It uses a front of the material exchanges. Converting those delays to proper intervals, distances or gravitational deflections would require independent calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.material_ping"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_material_ping"
~~~
