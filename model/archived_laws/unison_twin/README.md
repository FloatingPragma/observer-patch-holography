# Can a charged clock return older than the clock at home?

Unison Twin tests one double and one vacancy on Level 0. The final law
remains open. A clock that turns at each hold can return older than the
clock at home under ballot order. Using the three existing port colours
for visits removes that reversal on every one-pair route. Both rules
leave the duration of a crossing invisible to the carried clock.

## 1 · Substrate

Use [Carry](../unison_carry/README.md) with its charged launch at the
double. The proof of one-pair delivery applies in either static order.
Keep the same ports, link matrices, pulse and electric update. The
[apparatus](routes.py) supplies loads, ballots and offer polarities on
the controlled routes. It can interchange the two offers. The variant
called wild keeps the random ballot and both measured offers. The
one-pair preparation remains supplied. All releases settle by repair.

**Ballot.** At home 0 the visits are 1, 4, 6 in that order. At 1, 2,
3 and 4 the preceding home on the ring comes first, an outside
neighbour comes second and the next home comes last. Move the double
from 0 through 1, 2, 3 and 4 back to 0. Each intermediate home keeps
it for one contact. At home 0 only the departure and return have
occurred when the double meets the vacancy at 6. The trip has four
holds against two local contacts at home. Staying at 0 instead gives
two holds against two contacts. The visits and polarities have positive
probability even without steering, given this opening.

**Ports.** Use [Weave's colours](../unison_weave/law.py). Visit links
in order of endpoint colour XOR 2, 3, 1. Each triangular face has
three different corner colours. Its three edge XORs are distinct and
nonzero. Each visit therefore pairs both homes at the same local slot.
All links of a colour are disjoint. Both homes can check this from
their received lists. The booking by ballot still identifies the base
ports. The apparatus columns give the actual visits.

Suppose the double returns to the launch home before strict repair
there. Write $D$ for that home's contacts before strict repair, $H$ for
holds of the double and $M$ for transfers. Start at the first contact.
At a hold, both clocks take their next turn. At a transfer only the
home clock turns. The receiver of the double has used exactly as many
local slots as the sender. Induction on the successive colours gives

$$D=H+M.$$

This counting identity holds for any route of the one pair with these
matched visits. There is no priority change before capture since the
opening disables requests and no earlier hit occurs. A different
visit rule need not give the identity. The same ring now takes five
transfers and three holds before the strict encounter, against eight
home contacts. The counts predict the signs below. They do not define
a spacetime metric.

## 2a · Observer measurements and effective quantum fields

### Two readable phases at fixed charge

In Carry a single occupied path has only a common phase. Give its
detector two relative phases using [three copies of the five
modes](law.py). The occupied blocks are one complete triplet and two
complete doublets. Keep a doublet in the third copy. Put each of the
other two blocks in an equal superposition of the first and second
copies. The second takes the free Spindle turn on a hold. The first
rests. The third carries the original scalar phase. This distinction
between the copies is a new apparatus setting.

For any common block transport $U$ the four alternatives acquire the
same factor $\det(U_3)\det(U_2)^2$. It has charge $-1$. Its extra
factor relative to Carry is $\det U$, common to the entire occupied
path. The implementation factors it out. A hold turns the two relative
amplitudes by the determinants of the Spindle blocks. The two angular
rates in gate units are $2\theta$ and $2r\theta$, where
$\theta=\pi/6$ and $r=(3+\sqrt5)/2$. The
[minor calculation](test_twin.py) checks this compression directly.

Why park one copy? For any number of copies all taking the same free
turn, let $A,B$ count triplet and doublet occupations. The generator is
the sum of a traceless triplet rotation and $2Q+(1+r)B$, with
$Q=A/3-B/2$. This follows by subtracting $2/3$ from each triplet
eigenvalue. An effect invariant under common triplet rotations and
charge rotations drops both terms other than $(1+r)B$ under conjugation.
At fixed charge the differences in $(A,B)$ are $(3k,2k)$. Fixed parity
makes $k$ even. All visible gaps are then multiples of $4(1+r)$ in
generator units. More copies alone cannot give two incommensurate
gaps in that comparison. This argument concerns a common free interval
with invariant effects. It leaves comparisons to other references open.

At the source, two quiet Spindle hands compare a null eigenvector
with each of the other eigenvalues. They turn at every local contact
until the strict encounter. A relay prepares fresh quiet hands on
receipt, turns them while holding and reads before onward transfer.
The home and carrier record two signs each when reunited at the strict
contact. The two settings read the cosine and sine on separate releases.
The quiet rates are $\theta,r\theta$. The gate calibrations are inputs.
A local contact never turns a clock during journal delivery or sealing.

### What the signs resolve

Homes 0, 1 and the vacancy home check delivery. For each of 13 settings
we use 384 complete releases for each quadrature. The
[decoder](decode.py) takes sign sums and sample size. It uses no path,
contact count, expected duration or service index. For fixed durations
and calibrated instruments it inverts binomial tails for the 136 means
at 99% simultaneous coverage by a union bound. Each interval of width
$1/4096$ in the supplied window $[0,14]$ survives if every midpoint
prediction is inside the corresponding limits enlarged by the angular
rate times the half width and a numerical allowance. This is a floating
point calculation. The limits concern repeated identical preparations
under the random instrument model. They do not recover an individual
duration from two signs.

| Visit order and release | Home | Carried |
|---|---:|---:|
| Ballot, stay | 1.860 to 2.148 | 1.933 to 2.072 |
| Ballot, ring | 1.867 to 2.110 | 3.905 to 4.055 |
| Ports, stay | 1.877 to 2.143 | 1.907 to 2.058 |
| Ports, ring | 7.785 to 8.084 | 2.916 to 3.055 |
| Ports, omitted launch | 0.857 to 1.128 | 0.946 to 1.056 |

All 34 two-frequency readings retain the predicted duration in a single
interval in the specified window. Exact phases would identify one
common duration since $r$ is irrational. With finite errors a second
window from 1728 to 1742 admits both ring comparisons again. For
example the ballot home also allows 1729.88 to 1730.13. The short
window is essential. The signs do not prove zero timing noise.

## 2b · Emergent consensus universe

For a flat inertial home frame the [return requirement](../REQUIREMENTS.md#clocks-and-signals)
would imply $H\le D$ if these calibrated readings measured proper
time. Ballot fails even at zero assigned range. A constant change of
relative units cannot rescue both its moving and stationary comparisons.
At rest the two clocks share a path and must show equal proper times.
The stationary comparison therefore requires a multiplier of at least
$1.860/2.072$ on the carried reading. The trip needs at most
$2.110/3.905$. This exclusion concerns the stated instrument and
geometry. It does not exclude other lapses or clock laws.

With port visits, send the double from 0 to 1 and back. Interchange
the two homes in a second set. A vacancy at the next source contact
after return ends each experiment. Change the responder's dwell by
keeping the double at another meeting. Before reading any signs the
[forecast](release.py) gives the following triples in either direction.

| Return opportunity | Home | Carried | Relay |
|---|---:|---:|---:|
| First | 4 | 2 | 2 |
| Second | 7 | 5 | 5 |
| Third | 10 | 8 | 8 |
| Fourth | 13 | 11 | 11 |

Every interval for home minus relay contains two and lies between
1.69 and 2.31. Every interval for carried minus relay contains zero
and lies between −0.24 and 0.31. Without launch the source meets its
vacancy before a relay can receive anything. The four opportunities
use separate preparations. A single observer pair has yet to keep
calibration across three events on one uninterrupted history.

In this sector the mobile clock turns **only during dwell**. The rule
assigns exactly zero extra turn to flight at any field strength.
The difference of two home turns could all be contact latency. A
positive distance would need independent ranging. Even with that
ranging the mobile reading would provide no positive elapsed time in
the transfer itself. A clock on a tag with identical holds is still
compatible. Multiplying the whole occupied amplitude by an arbitrary
phase at every hold leaves every detector probability invariant.
The [phase control](test_twin.py) checks the entire delivered record.
No measured inertial mass, species, gravity or electron follows.

## Replay

Use the [Induction environment](../unison_induction/README.md#replay).
The Collider executes forward load visits. Python supplies the clock,
electric and detector operations. Reverse disjoint visits with NumPy
and compare every complete release byte for byte.

~~~sh
python -m model.candidate_laws.unison_twin.release "$LDC" twin 5
python -m model.candidate_laws.unison_twin.decode twin/manifest.json
python -m pytest -q model/candidate_laws/unison_twin
~~~

The [sign receipt](readings.json) includes the manifest SHA-256,
first seed and count for each contiguous booking, and the sum of
each pair of signs in home, carrier and relay order. In the 128
unsteered releases the rows instead give destination, transfers,
holds and the two terminal signs. The destination differs from 0
on 57 of 64 ballot and 61 of 64 port releases. These varying routes
do not enter the fixed duration intervals. The manifest hash identifies
the local archives. Compare the readings on a different build.
