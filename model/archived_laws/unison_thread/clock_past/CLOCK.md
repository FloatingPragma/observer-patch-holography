# How much free clock motion do the early signs require?

**1 · 2a · 2b.** On ordinary L3-1643001, 4,002 hand readings in
397's recorded past reject a model with every free turn stopped.
They set a lower bound on the largest accumulated free turn since
preparation or reset. Converting this bound to a proper frequency
requires an interpretation of the journey on writes 54 and 55.

[Plan](PLAN.md) · [Receipts](source.json) · [Readers](clocks.py) ·
[Scoring](read.py) · [All comparisons](result.json) · [Clock aliases](ALIAS.md)

## 1 · Which signs?

The sphere reached consent after 850 active writes. Receivers 397
and 440 seal at 894 and 892 and agree on the active records. Through
53 there are 5,364 signs. Keep a sign at home $j$ on write $t$ when
$t+d(j,397)\le53$, where $d$ counts previous-version links. This
selects what contributes to 397's commitment. The full settings
needed to read it can arrive later. Each origin counts
$\pi/(6\log 3)$ per active write on its reference clock.

One calculation propagates the hand forward. Another follows each
detector backwards through the measured exchanges to its last reset
or initialization. Both rebuild links from the first pulse and
measured transfers. They agree on all releases, reset origins and
swap counts. Positive probabilities differ by at most
$1.17\times10^{-9}$ across both forecasts. Signs enter only the score.

## 2a · A bound even with unequal free durations

Compare the unit free turn with a rival keeping the same pulses,
exchanges, link evolution and instruments. The rival may distribute
nonnegative free durations arbitrarily. Let $C$ cap their **sum
for each read** since initialization or reset. For either observed
answer let $p$ be its probability with all free turns stopped.
The projective angle to the answer subspace is $\arccos\sqrt p$.
Intervening unitary maps preserve angular distances. Each free
rotation can change the angle by at most half its spectral span
times its duration. Thus the answer probability is at most

$$
 U(C)=\cos^2\!\left[\max\left(0,\arccos\sqrt p-
 \frac{\pi(3+\sqrt5)}{24}C\right)\right].
$$

Divide the product of unit-turn probabilities by the product of
these upper bounds. Subtract $10^{-6}$ from each numerator term
and add it to each stopped probability before computing $U$, capped
at one. This numerical allowance is assumed. Conditional on the
settings, separate reset segments use fresh draws and signs do not
steer repair. The ratio is bounded above by the likelihood ratio
against each allowed rival, so its upper tail at 4,200 is at most
$1/4200$. Invert this monotone test and take the smaller lower
bound from the two readers.

There are 14 nested pasts and three groups per past, including
empty ones. The union bound gives nominal 1% error for these 42
comparisons. This retrospective calculation reuses studied records.
It does not include selection across earlier research.

| At 397 through 53 | Signs | Positive | Unit prediction | Log advantage over stopped | Excluded cap through |
|---|---:|---:|---:|---:|---:|
| All | 4,002 | 884 | 918.86 | 796.90 | 0.17442 |
| No exchange since reset or start | 78 | 20 | 21.22 | 17.15 | 0.08680 |
| At least one exchange | 3,924 | 864 | 897.64 | 779.75 | 0.17421 |

The log threshold is 8.343. The first row requires at least one
segment above its reported cap. There is no claimed duration for
each tick or for a missing sign.

## 2b · A conditional proper-frequency test

Use the [long route and principal action calibration](../ring_scale/GRAVITY.md).
Suppose 397 is a radial station of a flat coasting shell, and all
tested trajectories lie in the future Milne cone and causally
precede the corresponding commits. Let $s=\sqrt{T^2-r^2}$.
Proper durations along any one causal chain sum to at most its
increase in $s$. The trip requires $s_{55}/s_{53}>12499$.
A constant rate $\nu$ in free-turn units per proper time must then
satisfy $\nu(s_{55}-s_{53})>2179.97$ using the unrounded first row.

For the stronger placement, alternate 397 and 440 at labels
$53-4k$ along 397–394–441–443–440. Localize these commits in their
assigned shell triangles and require the version dependencies to
be causal. Each leg increases $s$ by a factor above 111.79, even
allowing interior shortcuts. A lower bound $C_k$ from that earlier
past therefore requires

$$
 \nu(s_{55}-s_{53}) > 12498\,(111.79)^k C_k .
$$

The strongest case uses 111 signs in 440's past at 9, with
$k=11$ and $C_k>0.0486285$. It requires over
$2.07\times10^{25}$ free-turn units of **rate times 397's proper
interval**. No sign on that interval counts these turns. The two
reference ticks alone supply no upper bound on that product.
[Explicit timing controls](ALIAS.md) fit the sign forecasts while
allowing extra causal relations and phase-preserving transmission.

From the repository root, replay the compact deliveries with

```sh
python -m model.candidate_laws.unison_thread.clock_past.read
```

Ordinary manifest SHA-256
`aa8f9979bf4f6ffe0d1681dcc750680eea4a592479365d370885afade75ab60c`.
