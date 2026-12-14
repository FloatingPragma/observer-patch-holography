# Can each station simply wait before forwarding a report?

**Even a different wait at every entry fails the stationary bearing test.**
On the clock and optical assumptions below, at least one path needs more
than .003 additional observer-0 intervals. An angular gate on one receiver
can fit all 42 clock thresholds and four external reports. A fifth report
breaks that particular geometry at three separate receivers.

[Reader](service_time.py) · [Results](service_time.json) · [Checks](test_service_time.py) ·
[Previous bearing test](shell_ray.md) · [Seven histories](../slice202/ranges.md)

## Distinguish accepting a message from sending it on

Use the same registered v4 Level 202 histories, radius 13,952, seed
2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
In [panel order](service_time.json) the stations are observer 0 (C),
its suppliers N₁, N₂, N₃, the distant A and its neighbours H, K.
These are local indices of commits, starting at each receiver's own home.

| Home | C | N₁ | N₂ | N₃ | A |
|---|---:|---:|---:|---:|---:|
| R 1548243015 | 2939 | 2938 | 2940 | 2938 | 6665 |
| S 1451666023 | 2938 | 2937 | 2939 | 2939 | 6556 |

Test a description where a dependency exists exactly when the receiving
commit accepts the report by its assigned time. The sender releases its
commit after an arbitrary nonnegative wait common to all destinations.
Travel takes shortest optical distance plus a nonnegative path delay at
most ε=.003. Use increasing acceptance clocks. Set C's times to its indices,
give N₁ any positive affine clock, and allow arbitrary epochs and other
clock rates. Limit the external homes R and S to 12 intervals between their
own acceptance and release. This is a generous supplied cap, not inferred
from the archive.

Assume the [same static spherical optical comparison](shell_ray.md#keep-the-clocks-add-the-reports)
centred at A, with radial distance u and angular radius W. Require W′ ≤ 1
along the rays and W > 3700 within one optical interval of C. These are
independent geometry hypotheses here. Earlier shell bounds derived using
instantaneous release cannot be imported unchanged.

## A previously unused absence at N₂

Write d=u(C), P and Q for distances from C to N₁ and N₃, and
rᵢ=d−u(Nᵢ). Let n=2938. Write N₁'s times at n−1 and n as n−1+α and
n+α′, N₃'s at n as n+β. C's wait at n is w. C's adjacent commits bracket
each supplier's, so α≤1−P, β≥Q−1 and P,Q≤1. The N₁ offsets at 1 and
13951 are within one of zero, hence |α−α′|≤2/13950.

* N₁(n) reaches A(n+3727), which misses C(n). Thus r₁>α′−w−ε.
* R **misses N₂(n+1)**, yet C(n) reaches it. By the triangle inequality R
  could not have reached C by n+w−ε, even counting only optical distance
  from R's release. R does reach N₃(n). Thus, writing h for distance to
  the indicated source, h_R(N₃)−h_R(C)<β−w+ε.
* S reaches N₁(n−1) but misses N₃(n), so
  h_S(N₃)−h_S(N₁)>1+β−α−ε.

For completeness the [ray bound](shell_ray.md#a-bearing-forced-by-time-comparisons)
still applies with adjusted margins. For either external home X with release
time t and C,A receipts a,b, C(0) cannot reach X and waits at most two
because C(0) reaches N₁(1), which reaches C(2). Hence
t<h_X(C)+2+12+ε and t+h_X(C)>a−1−ε. For Y within one of C, h_X(Y)>1460.
C(b−1−3728) reaches A(b−1), which misses X, giving
t+u(X)>b−1−3728+d−ε. Since t+h_X(C)≤a,

    m = u(Y)+h_X(Y)−u(X) < 3728+a−b+3+ε.

This gives m<5.003 or 113.003. The outward cosine exceeds
1−m(1/1460+1/3700) on the corresponding shortest paths. Consequently
|∇h_R+∇u|<.098 and |∇h_S+λ∇u|<.452 at λ=.892. Integrating along the
baselines gives r₃<β−w+ε+.098Q and
h_S(N₃)−h_S(N₁)≤λ(r₃−r₁)+.452(P+Q). **The same w cancels.** Together,

    1 < (1−λ)(2−P−Q) + λ(.098Q + α−α′) + .452(P+Q) + (1+2λ)ε
      ≤ 34871369/34875000 < 1.

The maximum uses P=Q=1. If the N₁ clock can vary instead, zero path delay
requires α−α′>.0096, so this particular N₁ interval must be shorter than
.9904 in C's units. Repeating the first comparison at n−1 instead of n
also forces C's wait to fall by more than .0096 between the same two entries.
Neither duration is directly measured.

## A gate that works, then fails to transfer

Combine two existing sets of supplied [flat coordinates](../slice202/ranges_relax.py)
and [additional home positions](../row_28/expansion.py). They use the same
seven stations and simultaneous home epochs, unit rates and no sender waits.
At N₃ alone delay admission by one entry if the bearing back to the sender
has cosine between −.99 and −.5 relative to the direction to A. This gate
was chosen after inspection. It delays 1451623809 and 1451666023, and
leaves 1444937728 and 1548243015 alone. Exact squared distances recover
all 28 arrivals plus every station threshold. Forwarding only at recorded
commits gives no earlier route. Continuous relaying through N₁ would beat
the gate on both delayed reports. No bearing was recorded.

Now keep that receiver geometry and gate. Use only the C and A counts for
[a different home, 1510014976](../slice202/ranges_space.md). Allow any new
position and epoch T for that single event, with no sender wait. This is a
retrospective test on a separate report, not a prospective sample.

Let r,s be its distances to C,A. Then 9278<T+r≤9279 and 7394<T+s≤7395,
so r−s>1883. A's home did not reach the new home, so T<s and s>3697.
On the C to A axis put C at zero, A at d=3727.005 and write x for the
new home's projection. By the cosine law

    x/r > 1883/d,
    (x−d)/s > [2s·1883+1883²−d²]/(2ds) > .129.

N₂ is .998 toward A from C. H and K are .998 before and beyond A.
Squaring the distances gives the following predictions. None of these
receivers has the gate.

| Receiver | Optical comparison | Predicted first count | Actual |
|---|---|---:|---:|
| N₂ | shorter than C by more than .504 | ≤9279 | 9280 |
| H | longer than A by more than .128 | ≥7395 | 7394 |
| K | shorter than A | ≤7395 | 7396 |

A [different placement](../slice202/ranges_space.py) fits the fifth home
and all seven thresholds. The contradiction concerns transferring the
specified chart. It establishes neither universal processing delays nor a
gravitational signal. Journal order alone need not describe every possible
light path.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.service_time"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_service_time"
~~~
