# Which events can homes 0 and 15 put in order?

**2a · A received sign.** In [Pair and Duplex](exchange.py), each new
message carries the parity of a free-spin count at the sender. Both
homes recover all eight signs in each run. The programmed detector
reacts four commits after a sign is chosen. A passive comparison of
the same reports resolves each sign after three. That is one commit
before the earliest delivery of the sender's corresponding journal
prefix along the reference links.

**2b · A shared causal set.** The receivers agree on the entire finite
order of public prefix dependencies in each of four settlements.
They also agree on the specific signal comparisons below. Changing
which dependencies the order includes changes its comparable pairs.
A count of order intervals therefore needs the actual event definition
and a separate calibration before it can imply physical dimension,
proper time or curvature.

[Reconstruction](causal.py) · [Counts, links and receipts](causal.json)
· [Checks](test_causal.py) · [Protocol](../unison/SPEC.md)

## All enrolled receivers

The [enrollment replay](consensus.py) takes the measured shortest
paths independently of the packet flood. At each home start with its
own final active commitment. At delivery step k hash the exact bit set
of origins at distance k into its journal. After the last nonempty step,
check a single terminal sign and the digest of all active packets
against its actual final seal. A disconnected home, inconsistent
digest, absent origin, incorrect receipt time or changed private seal
fails the check. [All 5,120 local seals](consensus.json) across the four
runs passed. Within each run every receiver has the same origin
packets, and can therefore reconstruct the same public order using
the rule below. The calculation assumes immutable, available payloads
and the integrity of their commitments. A seal check does not expose
another home's private terminal measurement.

## The verified public order

Take one settlement at a time. Write C(i,t) for home i's opening
commitment at t = 0 and active commitments through its local stop T.
Each of the 1280 homes contributes T+1 elements. A
[commitment](../unison/versions.py) includes its own previous root
and the previous roots of its three neighbours. Put a directed link
from each of these four predecessors to that commitment. The strict
order P is their transitive closure. Every link increases the local
version label by one. This gives acyclicity and local finiteness.

[Delivery](receive.py) checks the version histories and seals. We keep
each receiver's reconstructed records separately and compare every
public column, including the private-hand results that entered active
commits. We compute all graph distances on home 0's headers and
independently propagate one-hop origin sets using home 15's headers.
Both give exactly the same matrix d. For s < t,

    C(i,s) precedes C(j,t) in P    iff    d(i,j) ≤ t − s.

Necessity follows from one-hop copying. For sufficiency follow a
shortest path and use own-prefix links for any remaining steps. This
proves equality of the two reconstructed orders on every pair. It
also assumes the protocol's availability of referenced payloads.
Digest equality alone would not prove that availability.

| Records | T | Commitments | Direct links | Comparable pairs | Incomparable pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Panel or Pair | 37 | 48,640 | 189,440 | 286,235,720 | 896,664,760 |
| Reach or Duplex | 195 | 250,880 | 998,400 | 24,902,065,260 | 6,568,196,500 |

Each unordered pair counts once. At gap g > 0 take the number of
ordered home pairs with d ≤ g, including the same home, times T+1−g.
Sum over g. The results also give the counts omitting version zero.
Final deliveries and seals are separate local events. From the last
repair, home 0 needs 47 further delivery writes and seals on the
48th. Home 15 needs 44 and seals on the 45th. The final private sign
at each seal stays local. Neither home reads a global time.

The [extra port measurements](PANEL.md) change the active hashes.
Removing their extra column gives the quiet history for Panel and
the horizon history for Reach, byte for byte on the other delivered
columns. Hence each matched experiment has the same P and the same
recorded pulse comparisons. Pair and Duplex have the same respective
orders P but different field experiments. Distinct preparations are
never events of one history.

## Information that travels by a different route

Homes 0 and 15 are four hops apart, for example along 0, 3, 1, 12,
15. The signed corner pairs are (166,163) and (415,408). Every
source and destination corner is two field edges apart. For an
impulse at the opening after count s, the differential rate response
at the first four closes follows directly from the
[Arc strokes](../unison/candidate.py). Let B be the shared
[stencil](PROBE.md) and e the signed unit source. With the same
additive disturbances and load decisions, eliminating position gives

    p₁ = e,    p₂ = (B−I)e,    pⱼ₊₁ = B pⱼ − pⱼ₋₁.

The two half kicks across a boundary combine into the full restoring
kick. Thus the receiving difference first has support on the third
close. There are six signed two-edge paths. The four through 406
cancel. The paths through 46 and 43 sum to 0.03987521104. Symmetry
gives the same transfer in reverse. The comparison assumes the
calibrated field stencil. It predicts what changes in the actual
receiver reports under omission of a launch.

**Reach.** The first scheduled pulse follows home 0's count 173.
Home 15 detects it on 176 and replies immediately at the next
opening. Home 0 detects the return on 179. Four repetitions add
4, 8, 12 and 16 to each label. The last hit is at 195. Home 15's
first trigger precedes possible prefix receipt of C(0,173) at 177.
The pulse is booked in advance. Its activation at the opening only
uses the completed count. Its drive entry belongs to C(0,174),
which is not the cause of an already launched pulse.

The [ten truncated controls](TRIPS.md) are other completed runs.
Reach's detector inputs coincide with the late run. Its five matched
controls allow only the first k replies for k = 0 through 4. The
short rise controls make the same comparison on Panel's allocation
with stimulus present. Panel itself has no such pulses or hits.
At the first omitted reply the two home 0 histories agree through
the preceding sample. In all ten comparisons the measured difference
at the return is 41812.18929, the predicted response times 2²⁰.
This contribution alone lies below the 49152 threshold. An existing
residual between 26217 and 26926 combines with it to produce the hit.
The muted relay listener can itself fire spuriously after its actuator
is disabled. The decision uses actual launches and home 0's response.
For the outward leg the predicted contribution is 653.31546.
Subtracting it leaves the relay below its 256 threshold. That last
subtraction is a linear prediction, separate from the reply controls.

**Pair and Duplex.** Both receivers replay the [exchange](exchange.json)
and match every impulse to the local X-count parity immediately
preceding it. Ages start at release, after 0 and 158 commits
respectively. Sends alternate from age 5 through 33 in steps of four.
A reply uses its own newly measured sign. For Pair the sequence is
− − + − + − + +. For Duplex it is + − − + + + − +.
Each trigger is at age s+4 for a send after age s. Hence all eight
send-to-trigger links are already in P in each experiment.

As an exploratory passive detector, flag the first crossing of
absolute residual 8192 from below, using the residual of the original
listener. Keep its threshold of 16384 for feedback and subtraction.
This passive rule uses only current and earlier local reports. It
decodes every sign at s+3. On the eight Pair controls with exactly k
transmissions it recovers precisely the first k for k = 0 through 7.
Taking the active residual minus control at the receiving station for
each first omitted pulse, then multiplying by the sent sign, gives
0, 0, 10453.04732 and 28314.40450 over four writes. The calculated
sequence agrees within 10⁻⁷. These omission controls are on Pair.
Duplex has the direct sign comparison. No passive hit changed a
reply decision. This finite reading establishes neither a general
channel capacity nor a calibrated physical light speed.

## Adding specified event links

Separate the activation of a pulse from inscription of its drive.
With the protocol's local gate, count s must complete before the
next opening can act. Include the path from C(i,s) through that
action and the field to the receiver's registered close C(j,s+g).
The new relation on commitments is the transitive closure of P
and just these paths. For passive detection the receiving rate
already belongs to the corresponding commit. Its local decoding
is retrospective. Calling this a comparison available at that
version requires the fixed pilot and previous local history.
No current sender hash is transmitted by the pulse.

* Reach's ten three-write legs add 21,499 comparable pairs.
* Pair and Duplex add zero with the actuating thresholds. Including
  their three-write passive readings instead adds 14,028 and 24,172
  respectively. These counts compare the alternative records against
  P on their own settlements. The different totals reflect the
  different locations of the exchanges within their records.

For a three-write link a,t to b,t+3 the original home distance is
four. A newly ordered pair of homes i,j must satisfy
d(i,j) = d(i,a)+4+d(b,j), with version labels exactly t−d(i,a)
and t+3+d(b,j) inside the record. Any slack already gives a prefix
path. Conversely these conditions give one new pair. Two or more
shortcuts cannot create a further pair here. Between the first
shortcut's entry and the last one's exit they cost at least six
versions and the relevant homes are at distance at most four.
Each new pair determines the orientation from the nearer endpoint
and then the entry time, preventing double counting. The tests
compare this count to explicit graph closure on a smaller example.

## What else the execution depends on

Each service also resolves three ordered load contacts per home,
shared corner operations, and a [distributed consent](../chime/sphere.py)
before committing. On these meshes the presence bits for vacancies
and doubles propagate by neighbour OR for 47 internal rounds,
including at initialization. The flag controls whether repair
continues. Those rounds are absent from the public version count.
Shared records of a contact do not order the two closing commitments
that contain them.

If one includes the full service barrier, each home must finish
its previous version before entering the next local service, and
all homes contribute to the flood before any next closing commit.
Under this procedural dependence all different-version pairs are
ordered. The counts rise to 1,151,795,200 for the short runs and
31,309,824,000 for the long runs. This is a dependency on completion
of work. An OR flag carries only two bits and generally gives no
way to recover a distant individual result. Even its value can be
unchanged after a distant input changes. The sampler's sequencing
within arrays adds no independently measured elapsed time.

The three relations answer different questions about these records.
Prefix delivery, detectable signals and service prerequisites can
disagree. A causal set used for a physical reconstruction must
identify which of these comparisons supplies its events and how
its order is related to calibrated clocks, ranges and volume.
