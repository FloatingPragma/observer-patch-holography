# What pays for the delayed response?

[Preparations and clocks](README.md) · [Meter](field.py) ·
[Counts](detector.py) · [Controller plan](RETURN_PLAN.md) ·
[Corrections](return_path.py)

## How is the voltage applied?

Use two independent guide deliveries to the same receiver.
On the first success launch at port u. After t local
attempts read the lower at Y. Choose an independent
uniform reference port R. In a separate empty cell move
another lower from Y to R with full swaps along a shortest
route. In the alternate program remove the first link of
that route before choosing another simple route. For Y = R
no internal move is required. Load and withdraw the extra
lower through distinct blank links for one work unit
in total. Keep all signed internal readings. In the
opposed experiment reverse exactly that preload. On a
first miss omit the preload. On a second success load
at v, allow t attempts on this cell and measure the
change in its electric work at the next attempt. On a
second miss no work occurs at that stop.

Orient the seams and write B for incidence with +1
at the tail. Count electric readings in multiples of
three. Then the energy in work units is half the sum
of their squares. The preload f satisfies Bf = eᵧ−eᵣ.
A lower moving from tail to head adds one on that link.
When the lower has port law q the expected next current
is Bᵀq/60 in column notation. All placement probabilities
are independent of f. In particular the entire intervening
current n has the same law with either sign of f.

The change at the last attempt with current d is
(n±f)·d + ‖d‖²/2. Subtract the negative arm from
the positive and average over independent preparations.
Let p and q be the conditional terminal port laws.
The result, conditional on both deliveries, is

    W₊−W₋ = 2 E[f·d] = (p·q−1/12)/30.

This is also the excess probability of two independent
terminal reports agreeing, divided by 30. The dependence
on route cancels. For sharp inputs the matrix of
contrasts multiplied by 30 is K^(2t)−J, forecast with
the neutral calibration at double delay. Thus the same
triplet that governs late arrivals governs a measured
work difference. The signal falls with time. For an
initial mixture x and a second mixture z the leading
term is a^(2t) (xV)·(zV).

## What did the meters see?

The [meter](field.py) propagates the joint distribution
of current port and signed transfer count separately
for every link. At the final offer it uses the registered
write on the sum of those counts and the chosen preload.
It keeps zero work and both signs. The meter receives
no pilot forecast. The [detector](detector.py) draws
work histograms for both signs, all 144 sharp launch
pairs, both routes and each of the four homes. It checks
a separate terminal equality bank, including all 924²
mixture pairs by averaging the measured sharp entries.

| Attempts | Largest error / third singular value | Largest bound / third singular value | Largest mixture coincidence error |
| ---: | ---: | ---: | ---: |
| 24 | .06125 | .07068 | .000531 |
| 36 | .01533 | .04236 | .000043 |
| 48 | .00442 | .08887 | .000034 |

The errors use operator norm for signed work per
attempted delivery pair. The third singular value of
the measured matrix bounds the error of every rank-two
forecast from below. The error budget includes the
discarded modes and measurement uncertainty. Each test
also leaves room for the error in that singular value.

The two-arrival rates on the four guides are .000058397,
.002729122, .000003611 and .000218304. Count all four
delivery patterns. Stratify the work measurement on
two arrivals and multiply by the measured joint rate.
The other patterns have zero contrast by construction.
This uses N simulated draws in the two-success stratum,
in addition to N trials of the four outcomes. It does
not assume N ordinary guide trials deliver N pairs.
At Level 3, 48 attempts, the first diagonal contrast is
about 3.27·10⁻¹⁰ per attempted pair.

With h = log(2·10⁹)/N, a trial rate r̂ gives the Bernstein
radius √(2h)u+2h/3+δ where δ = 2·10⁻¹¹ and
u = (√(2h)+√(2h+4(r̂+2h/3+δ)))/2. This inverts the
variance bound by the true mean. Compare this joint
rate to the square of the one-arrival frequency, adding
the [one-arm error](README.md#calibration-errors-and-replay)
through that square. For the work sample, an attempt
moves with probability 1/12. Its absolute price is at
most t+1.5. The second moment is at most t/180+4.5/12
since the queried link is uniform, E‖n‖² ≤ t/12 and
(x+y)² ≤ 2x²+2y². Use the resulting Bernstein bound on
each mean. For the difference multiply by 60 to include
both signs and the factor 30. The matrix norm error
is at most twelve times this entry bound. The code
weights these errors and the neutral calibration by
the measured rate and adds the error on its normalization.

## Can this work be the cost of a stationary charge?

Start with blank links. At the current port X after a
launch at i, Bn = eᵢ−eₓ. The conditional mean increment
is 1/24 + (1[X=i]−1)/60. The first term is the price
of one move times its probability. The other term
follows by pairing the present field with the expected
next current. Thus

    E[U(t+1)−U(t)] = 1/40 + (K^t)ᵢᵢ/60 → 19/720.

The electric work keeps increasing under service. It
stops changing when the attempts stop. Summing this
identity gives the blank price U(t). For a single
successful delivery the guide adds its own release work
and the docking price. For two attempted deliveries at
success rate r, averaging over polarities, include
two guide costs, r for their two docks, 2r U(t), r
times the last blank increment and r times the preload
price. The latter is 1 plus the mean internal price
.75 on the first route or 23/24 on the detour. The
first success pays it even if the second fails.
The external stores, operation of the controller and
recording apparatus have no independent rest calibration.

## A bounded alternative on the same terminal records

Require a shortest path from i to X after each ordinary
offer. On blank links every integer flow with that
divergence has squared norm at least the distance.
Indeed each integer square dominates the absolute
current. Pair the divergence with distance from i,
whose slope is at most one on an edge. A shortest path
attains equality and any minimizer must direct every
unit along increasing distance. Unit supply then leaves
one path without branches. This minimum applies to the
blank comparison. Keep a preload separate when present.

If an ordinary transfer leaves a minimum field, do
nothing. Otherwise move the lower back across that
link, retrace the previous path and follow a uniformly
chosen shortest path to the same new port. Every extra
swap has an electric price. The rule retains the choice
and all past records. Each full swap has an inverse.
A second controller chooses uniformly among shortest
paths minimizing the absolute current difference. It
retraces only the unshared suffix. A swap can change
one unit on just one link. The [enumeration](return_path.py)
verifies equality to this lower bound for each branch
of the second controller. The claim concerns the next
correction with its specified incoming path and endpoint.

For each of twelve origins enumerate every shortest
path and all five moving offers. A known previous
endpoint can distinguish paths. Use the distribution
conditional only on the start and current terminal.
The calculation checks four uniform distance shells.
If M expands each shell into uniform endpoints and
uniform shortest paths to each, then M times the full
transition equals the four-shell transition times M.
The initial shell contains just the origin. Induction
gives the claimed distributions at every stop.

The two controllers leave the mean signed comparison
unchanged even when the last price includes correction.
For a fixed origin the mean path current is a gradient.
The cell symmetries fixing the origin exchange both
ends of every link within a shell and act transitively
on the outward links between each consecutive pair of
shells. Equivalently, average the enumerated shortest
paths with the four shell weights. The mean is zero
within each shell and constant between successive
shells. Its change has the same divergence as the
ordinary expected current. Two gradients with the
same divergence agree, by taking the norm of their
difference. This proves equality for each preload.
The [signed histograms](return_path.py) test both
routes at all three stops. A moving trial costs at most
6.5 in absolute value after including the preload, by
the two path lengths and the change in distance.
A stationary trial costs zero. The same Bernstein
calculation with variance bound 6.5²/12 gives an
entry radius below .000176 after scaling.

| Attempts | Uncontrolled mean energy | Corrected mean energy | Mean correction at next attempt |
| ---: | ---: | ---: | ---: |
| 24 | .791493 | .534593 | −.018228 |
| 36 | 1.125981 | .629231 | −.021716 |
| 48 | 1.451193 | .681754 | −.023716 |

With uniform endpoints the corrected mean electric
energy is .75 and the largest is 1.5. An intervention
is necessary on 29/720 of all attempts for either
controller. Count 10 same-shell moves from depth one,
15 nonminimal moves from depth two and four from depth
three. Each directed move has probability 1/720.
Their total mean correction is −19/720. The full and
shorter controllers respectively require 124/720 and
112/720 extra swaps per attempt. Counting positive
parts of every write including the ordinary offer
gives 46/720 and 43/720. These are blank readings.
The extra appointments can be detected even when
the signed mean agrees. The bounded energy uses a
changed apparatus and recovery of negative work.
