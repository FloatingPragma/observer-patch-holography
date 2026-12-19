# Can one write at 397 fit three physical contacts?

**2a · 2b.** On ordinary L3-1643001 each of writes 54 and 55 fails
a local timing test if all three contacts are ordered point events
on their shared edges and signals stay on the moving shell. Even
with interior shortcuts, a flat coasting model with a fixed angular
station needs a radius increase by **more than 745,753 times per
write**. A sufficiently fast coasting model can fit the timing.
The test concerns how one maps records to physical events. It does
not measure a radius increase or a proper clock.

[Reader](read.py) · [Receipts and bounds](receipt.json) ·
[Finite algebra](Altitude.lean) · [Tests](test_contact.py)

## What 397 and 440 can compare

[Ordinary delivery](../clock_past/source.json), 850 active writes.
Observers 397 and 440 seal at 894 and 892. Their active reports
agree. The [first 53 writes](../clock_past/pack.py) and the
[step measurements](../ring_scale/REPLAY.md) have the same original
files and seals. The reader verifies the overlap at 52 and 53 and
both endpoint words of all 105,600 contacts on writes 1–55.

| Write at 397 | Partners in order | Words | Signs of the load changes at 397 |
|---|---|---|---|
| 54 | 394, 389, 399 | 12, 40, 40 | +1, 0, 0 |
| 55 | 389, 394, 399 | 40, 28, 10 | 0, −1, 0 |

The records order the three slots. No slot has a prescribed duration.
Each active write advances the local reference clock by $\pi/(6\log 3)$.
The [coupled calibrations at 394](../ring_scale/README.md) give
$b_i,d_i=1/3$ to the adopted $10^{-8}$ margin on both writes using
the principal phases. Transfer the same action coefficients to 397.
Under the [integrated equilateral action](../ring_scale/GRAVITY.md)
with 1,280 homes, Cauchy–Schwarz gives the following bound on each
interval from the preceding close to this one.

$$
 q_i=\int_i d\tau_A/R \le \sqrt{8\pi\sqrt3\, b_i d_i/1280}
 < Q=0.06147153 .
$$

This step assumes the action integrals describe the same shell
interval as 397's proposed proper clock. Allow the positive action
weight to vary. No individual sign establishes this calibration.

## Why three contacts matter

Use the supplied [round chart](../../unison/round_screen/geometry.py).
The corners of 397 are 153, 487 and 491. Each neighbour shares
one distinct edge. **Assume** each comparison is a common event
on that edge, the three events are successively causally linked
in slot order, and the previous and current commits bracket the chain.
This includes unchanged-load contacts. Legal order and matching
reports alone leave open distributed detectors, parallel work and a
common cause. This is a stronger placement than following only
[the transported vacancy](../one_write/LARGE.md).

Call the edges in visit order 1, 2, 3 and their opposite unit vertex
directions $x_i$. The perpendicular distances $h_i$ from $x_i$ to
the planes through the origin and the opposite edges are all at least
$h=0.1334388$ (rounded down). The middle event's unit direction on
edge 2 is $a x_1+b x_3$ with $a,b\ge0$ and $a+b\ge1$ by radial
normalization. Project the two successive displacements onto the
normals of planes 1 and 3. Their unit-sphere chords satisfy

$$
 c_{12}+c_{23} \ge a h_1+b h_3 \ge h .
$$

The same inequality holds cyclically for any two sides of the triangle
of events. Let each point miss its assigned edge by at most a unit
chord of $\epsilon$. Each two-chord sum can shrink by at most
$4\epsilon$. This is a deterministic allowance on localization.

For a worldtube with induced metric $-d\tau_A^2+R^2d\Omega^2$,
a comoving station at fixed angle, and signals confined to that
worldtube, even the **open** path needs $q_i\ge h-4\epsilon$.
This contradicts the bound on each write for $\epsilon<0.0179918175$.
The result allows arbitrary radial motion. A clock moving laterally
can accumulate less proper time than the comoving clock. One would
need a separate rate bound in that case.

## Allow all causal shortcuts in a flat coasting ball

Use Minkowski coordinates $(T,\mathbf r)$ inside the future cone
with Milne time $s=\sqrt{T^2-|\mathbf r|^2}$. On the shell take
$T=\sqrt{1+u^2}\,s$, $R=u s$, $u>0$. For two shell events of
unit chord $c$ the Minkowski causal inequality gives
$(s_2-s_1)^2\ge s_1s_2 u^2 c^2$. Hence the cost in $\log s$ is
at least $L(c)=2\operatorname{asinh}(uc/2)$. This bound allows
the null chord inside the ball. For a radial station at a fixed
angle $d\tau_A=ds$, so the available increment is $u q_i$.

* Allowing free angular endpoints, the two successive contacts'
  legs alone cost at least $L(h)$ by monotonicity and subadditivity.
  This open bound in $\log s$ does not need a clock rate.
* If 397 commits at one fixed direction, the legs from the previous
  commit and back to the current commit together cost at least
  $L(c_{31})$ by the triangle inequality and subadditivity.
  This closes the path for the **angular** budget. There is no
  causal link backwards in time.

Sort the three chords as $x\le y\le z$. If $x\ge h/2$, the cost
is at least $3L(h/2)$. Otherwise $y,z\ge h-x$ and
$L(x)+2L(h-x)$ is concave on $[0,h/2]$. Its minimum occurs at
one of the two endpoints. Thus each calibrated write requires

$$
 uQ \ge \min\{2L(h),3L(h/2)\}.
$$

Each term divided by $u$ decreases with $u$. At $u=219.97$ the right
side is 13.5221499 or more and the left is under 13.521893. Hence
**$u>219.97$**. Both costs increase with $u$, so on each write
$s_{\rm end}/s_{\rm start}>745753$. Even allowing $\epsilon=0.01$
by replacing $h$ with $h-4\epsilon$ requires $u>186.01$.
The open bound alone, with the same clock conversion granted,
would give only $u>75.45$.

For exact shared edges, applying the [two-step weight inequality](../ring_scale/GRAVITY.md#how-much-freedom-must-the-flat-explanation-use)
to the product of the two radius ratios requires
$\sup m/\inf m>745753$ even after rounding the measured coefficients.
If the same coasting shell and point-contact assumptions apply
throughout the earlier record, the 52 intervals from close 1 to 53
give $s_{53}/s_1>10^{305}$ for the same fixed anchor. Even dropping
the fixed angular anchor **on these earlier writes** gives a factor
above $10^{152}$ from the open bound alone. These extrapolations
use $u$ from 54 and 55 and the observed earlier orders. They require
no earlier fitted gauge coefficients. They do not establish an age
or turn the modular clock into a fixed proper-frequency oscillator.

## Positive timing controls

Use nominal $q=\sqrt{8\pi\sqrt3/1280}/3$ per interval and
$m/R=\sqrt{8\pi/(1280\sqrt3)}$, which gives the nominal action
coefficients. At $u=256$, choose 397's fixed direction with vertex
weights $(.998,.001,.001)$. For 394 and 389 put the shared points
0.001 of the way from 153 toward 487 and 491 respectively. Use the
opposite midpoint for 399. Radially normalize all directions.
Both observed orders at 397 cost under 0.05551 in $q$. Positive
waits fill the remainder. This example checks the two local chains.

There is also room for all recorded contact orders through 55 in
a more extreme example. Put a shared point at each edge midpoint,
station commits at fixed directions, and use $u=8192$. Merge
the two copies of each contact. Layer by predecessors in both
local lists, taking all currently available contacts together.
The reader finds at most 17 layers per write. Put them equally
spaced between the two sets of commits. The largest causal
transit cost between any two points on the shell, even via its
centre, is at most $2\operatorname{asinh}(u)/u$ in $q$.
Eighteen such legs cost less than 0.04265. This construction
fits the contact timing and prior-commit reachability. The common
schedule is a supplied placement. It does not locate every field
detector, test the free phases, or prove an embedding that
forbids additional causal links.

## Replay

From the repository root, using the compact delivered records

```sh
d=model/candidate_laws/unison_thread/contact_altitude
python -m model.candidate_laws.unison_thread.contact_altitude.read
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Altitude.lean")
```

The ordinary manifest SHA-256 is
`aa8f9979bf4f6ffe0d1681dcc750680eea4a592479365d370885afade75ab60c`.
The reader checks archive references and reruns the measured step fits.
Lean checks the projected lower bound, concavity interpolation,
localization allowance, worldtube contradiction and multiplicative
iteration. The physical placement, projections, shape of the cost,
chart calculation and numerical bounds remain explicit inputs.
