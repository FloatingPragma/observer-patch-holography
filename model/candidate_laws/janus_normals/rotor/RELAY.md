# Can home 11 change what home 0 sees?

**Janus Normals · relay experiment · 1, 2a and 2b.** Yes, through home 8. The effect sometimes has the opposite sign from the choice at 11. The four question lines tell 0 which sign to expect. This experiment supplies a fresh choice at the relay. The [nearest orientation experiment](COUNT.md) removes it. The final law remains open.

[Plan](RELAY_PLAN.md) · [Temporary Collider and independent rules](relay_kernel.py) · [Reader](relay.py) · [Records](relay.jsonl) · [Checks](test_relay.py)

## Three existing requests

**1 · Substrate.** On 80 homes, 8 answers 0 first and 11 second. Both 11 and 0 answer their third question from 8. Move three existing requests to the end of 8's first exchange, after 8 receives confirmation of its signed answer $v$. Use the same lines as booked. Toward a direction means choosing the end of the line with positive dot product.

1. Home 8 asks 11 its third question $A$, oriented toward $v$.
2. On receipt, 11 takes a fresh fair sign $s$. It asks 8 its second question $B$, oriented toward $sA$.
3. Home 8 asks 0 its third question $Q$, oriented toward $B$.

Home 0 uses the [early request service](REQUEST.md) with $z=\operatorname{sign}(v\cdot Q)$. It compares $zv$ to its second question and records the signed direction $r$. The third turn stays the same. Keep the positive first tags here. At every other eligible triple $i,k,j$, substitute those addresses for 8, 11, 0. Keep the direct early service at the remaining return contacts.

The relay can choose the orientation using only its booked line and the request it just heard. The three early requests each replace one later pulse. The pulse trace on the two paths ending at 0 checks their order after confirmation. The sphere uses 21 pulses per home on average before collection. Each first action can finish without any other first action. A pending question may delay the relay's third answer until the sender's first action but never delays a first action. Distinct actions write to different pending slots. This preserves termination under enabled work and agreement of the books across orders. The relay's new choice and the ordering within an exchange are properties of this apparatus.

## Recover the path from the book

The [reader](relay.py) uses the first twelve direct releases on each size. At settlement home 0 has every seal. Each incoming prefix has a unique author when matched against the first one, two or three pages of each author across those releases. Require the opposite receipt to identify the same contact and slot. The recovered first inputs agree with the [independent two-bit detector](EARLY.md). Of the 11 and 60 inputs, 3 and 20 have the two extra requests in the required slots. Order triples by final receiver. For estimates requiring independence, retain the first triple and then every triple disjoint from all those already retained. This leaves 1 and 12 triples respectively. Count exact predictions on all triples.

## The sign of a closed route

**2a · Measurement.** Read $s=\operatorname{sign}(A\cdot B)$ at the relay. Given that one bit, erase the orientations of the three question lines. Define

$$
 H=\operatorname{sign}[(v\cdot A)(A\cdot B)(B\cdot Q)(Q\cdot v)] .
$$

Each orientation occurs twice. Reversing any one representative leaves $H$ unchanged. In the actual exchange the first and third dot products are positive. Thus $z=sH$. Whenever the second question at 0 is on the axis of $v$, predict $r=sHv$ exactly. A negative loop means this prediction reverses the relay's choice. This sign concerns the finite direction chart. Assigning it to spatial curvature would require a separate physical identification.

| Homes | First seed | Service | Matched axes | Errors with $H$ | Errors copying $s$ |
| ---: | ---: | --- | ---: | ---: | ---: |
| 20 | 52200000 | Direct | 516 | 257 | 258 |
| 20 | 52400000 | Relay | 512 | 0 | 197 |
| 80 | 52300000 | Direct | 13646 | 6901 | 6774 |
| 80 | 52500000 | Relay | 13638 | 0 | 4988 |

In the direct control, compute the same reports on the same addresses. There is no deliberate relay choice. Neither the orientation of $A$ relative to $v$ nor the orientation of $Q$ relative to $B$ is enforced. At the specific 8, 11, 0 triple the relay prediction got all 665 matched cases right, including 238 reversals.

## Hide both intervening lines

Keep $s$, $v$ and the line of $A$. Hide the lines of $B$ and $Q$. For twelve directions write $S_{xy}=\operatorname{sign}(x\cdot y)$. Summing the two hidden representatives independently gives

$$
 \mathbb E[H\mid v,A]=S_{vA}(S^3)_{Av}/144 .
$$

By [integer enumeration](test_relay.py) this is $4/9$ on the same axis and $2/9$ otherwise. Averaging over the first line gives $7/27$, hence $\Pr(H=-1)=10/27$. The fresh second question has second moment $I/3$. Its orientation can change while its line stays independent. The measured mean of $s(r\cdot v)$ should therefore be $4/27$ or $2/27$. With one hidden line the same sum uses $S^2/12$ and gives $1/3$ or $1/9$ after detection. Ignoring an independent relay sign gives zero.

| Quantity | Expected | 20 homes, mean and interval | 80 homes, mean and interval |
| --- | ---: | ---: | ---: |
| Same axis | 0.1481 | 0.0651 [−0.2036, 0.3339] | 0.1407 [0.1026, 0.1788] |
| Oblique | 0.0741 | 0.0629 [−0.0554, 0.1811] | 0.0772 [0.0600, 0.0943] |
| Negative loop | 0.3704 | 0.3916 [0.3375, 0.4457] | 0.3702 [0.3624, 0.3781] |
| Early sine | 0 | 0.0422 [−0.2086, 0.2929] | 0.0005 [−0.0363, 0.0373] |
| Late sine | 0.5878 | 0.6154 [0.3411, 0.8897] | 0.5842 [0.5438, 0.6246] |

The [plan](RELAY_PLAN.md) gives simultaneous 95 percent intervals across all ten estimates. The first two rows use 166 and 858 readings on 20 homes, 8289 and 40863 on 80. The larger sphere excludes zero and the one-line rule in both groups. The smaller leaves both alternatives open.

For the [phase estimates](LOOPS.md#read-the-two-phases-independently), use all 429 and 19946 complete circuits. Read the actual sign $z$ on every early input. Given all first answers and question lines, the independent fair choices still make these signs independent and fair, since multiplication by $H$ only permutes their two values. Thus conditioning on $z$ leaves the independent lines uniform. The second and third detectors keep their previous conditional means. The late detector uses 1792 and 82927 readings respectively.

## Which change can two observers compare?

**2b · Shared history.** Repeat the first 256 and 512 relay releases. Reverse only the relay choice on the triple ending at 0, keeping every draw. On 20 homes use 2 and 8 instead of 8 and 11. The question at the relay stays the same. The returned question and the next request both reverse. The second signed answer at 0 changed on **44 of 44** and **96 of 96** matched axes. Off axis it changed on 130 of 212 and 256 of 416. Every signed direction at every other home stayed fixed. The raw pages can change. This paired intervention is a calculation with matched inputs. Neither collector has both histories in one book.

A fixed prearranged answer blind to a genuinely fresh switch cannot follow both choices. But a preparation sharing a tape with the readers can reproduce the observations. The pages do not certify independent randomness or an elapsed duration.

## Would a steady clock notice the round trip?

Compare the direct service to the relay on the same contacts. This is a further inference from the [direct phase measurements](REQUEST.md#what-does-the-change-establish-about-time), using their own simultaneous intervals. Freeze the local intervals across the services while allowing different rates at the five homes and arbitrary origins. Take the [same stationary batch model](CHALLENGE.md#what-can-fit-before-sealing). Let each contact on a circuit have batch cost $\ell>0$, and each detour leg cost at least $\rho\ell$. The requests to and from the relay are successive single pulses after confirmation and before the request to the receiver. The other costs may include further waits. This hypothesis must accommodate the relay on each circuit used in the direct test.

Write $a_j$ for the interval at $j$, $F$ and $R$ for the direct forward and reverse batch counts. Recall $R\ge F$ and $F\le4$. On the direct service write $q_j$ for the fraction spent turning and $W_j$ for the extra wait before turning. Put $x_j=q_j+W_j/a_j$. For $i\to j$ the two timing constraints give

$$
 3a_i\ge(1+x_j)a_j+(F+R)\ell .
$$

At the shortest interval this implies $a_i\ge F\ell$. Write $e_i=a_i-F\ell\ge0$. Summing the direct forward equations around the circuit gives

$$
 S=\sum e_i=\sum x_j a_j,\qquad 3e_i\ge e_j+x_j a_j .
$$

In the relay service each of the $m$ detours on this circuit adds at least $2\rho\ell$ before processing. Summing its forward constraints with the same $a_i$ gives $S\ge 2m\rho\ell$. The relay may wait and its phases need not equal the direct ones.

Starting at $j$, follow the four predecessors in the direct inequalities. Their excesses sum to at least $(40/81)(e_j+x_j a_j)$, by the geometric series of four powers of $1/3$. Thus

$$
 (121+40x_j)a_j\le81S+121F\ell .
$$

The function $x/(121+40x)$ is increasing and concave for $x\ge0$. Multiply the bound on $a_j$ by $x_j$ and sum, writing $X=\sum x_j$. Jensen's inequality gives

$$
 S\le(81S+121F\ell)\frac{X}{121+8X},\qquad
 X\ge\frac{121S}{73S+121F\ell}
 \ge \frac{242m\rho}{146m\rho+121F}.
$$

The [recount](deadline.py) reproduces the original direct digests. Weight the bound by the [actual accepted circuits](deadline.jsonl), including those with no detour. The 80-home sample has 19811 accepted circuits. For equal prices $\rho=1$, even with $F=4$ the mean of $X/5$ is at least 0.09682. The direct early and late intervals bound the mean of $q_j$ above by $0.031536/0.552021<0.05713$. Thus the mean of **$W_j/a_j$ exceeds 0.039**. The averaging here weights homes equally. The earlier deadline test weighted them by interval length.

Suppose there is no direct wait at all. The [direct bound](REQUEST.md#what-does-the-change-establish-about-time) already excludes capacities below six, so $F=3$. Even $\rho=0.36$ would require a mean fraction above 0.0586. The model cannot assign every detour leg at least 36 percent of its circuit's batch cost. This excludes a timing account with stated assumptions. It does not measure a speed. Unequal circuit costs within a ring, different clock rates between services, processing before receipt and waits all change the test. The small panel alone gives no such exclusion.

## Replay

The [pinned kernel](../RESULTS.md#replay) runs on whole spheres with a separate Python settlement and matching complete journal digests. The replay uses the ordinary contacts and positive first tags on both panels, 1024 releases on 20 homes and 4096 on 80. The direct panels reuse published openings.

Each hit row lists $i,k,j$ and four counts in order of positive loop correct, positive loop wrong, negative loop correct and negative loop wrong. The direction histograms give oblique then aligned scores in [increasing bins](EARLY.md#replay). Phase counts follow the [circuit format](LOOPS.md#replay). Paired rows give off-axis then matched cases, each in order of no change, third answer only, second only and both signed answers changed at 0.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
for task in relay deadline; do
    python -B -m "$m.$task" "$OPH_REPLAY_KERNEL" | diff "$d/$task.jsonl" -
done
python -B -m "$m.relay"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_relay.py"
~~~
