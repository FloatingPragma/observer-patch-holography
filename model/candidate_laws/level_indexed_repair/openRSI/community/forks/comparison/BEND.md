# How close to opposite can the two signals be?

**2a and 2b · A control on the optical comparison at 33 and 38.** Allow the shared signals to depart from opposite propagation directions by the same small angle in every survey. With equal turn units, **less than 0.00030 radians** suffices to fit all seven schedules. Counting incoming payments on each observer's own book also fits, with a departure below 0.00052 radians. These are upper bounds from explicit fits. No bending angle has been measured.

There is a way to separate the two clocks. With local bearings from the [installed regular face](../../../../PORTS.md) and the survey choices below, ask 33 whether its angle between receiving and sending on the shared link grows from F to G. **The turn clock predicts a decrease. The receipt clock predicts an increase.** The regular face example uses a larger departure from opposite directions.

[Seven schedules and checked books](seven.py) · [Replay of these fits](bend.py) · [Opposite directions](OPTICAL.md) · [Reference law](../../../../SPEC.md)

## What changes in the survey

Continue the [seventeen-worker comparison](FRAMES.md#three-readings), Level 2 seed 1492 after settlement with 14 million extra at 58. A unit starts at 33. The collector rules distinguish A47, D47, F, G, H, I and J. In each case the three marks at 33 occur together on exactly one trial in five by recurrence from the recorded periods. Use one vote per cleared trial. Each observer uses the single, pair and triple frequencies on its own three links as squared survey lengths, areas and volume. Use those angles for **incoming signal directions**. Keep the same three labelled incoming bearings in each observer's local frame on all seven schedules. Local sending directions may vary.

Each directed signal must have the same propagation direction and frequency at emission and reception when expressed in the survey. Use one Lorentz transformation per observer per schedule. Write $\theta$ for the angle between the two directed signals in the survey and set
$$
 k=\cot(\theta/2),\qquad 1-\cos\theta=2/(1+k^2).
$$
The departure from opposite directions is $\pi-\theta=2\arctan k<2k$ for $k>0$. Hold $\theta$ fixed across schedules. The azimuth of each observer's external pair about its own incoming shared direction is free, independently at each end and on each schedule.

This relaxes a geometric assumption. A single straight segment between stationary points gives opposite propagation directions. For $k>0$ the survey assigns directions to two signals and leaves open which paths or motion could give those directions. The fit supplies neither that geometry nor a law of light propagation. It also uses no cross-observer pair as an area.

## Two clocks on the same books

Write $A=33$, $B=38$. Each turn of three issues contains one issue to the other observer. Over a closed comparison put $r=$ B's turns divided by A's turns. Per own turn A receives $r$ from B and B receives $1/r$ from A. Use one multiplier $a$ at A and $b$ at B to turn every local count per turn into a frequency, including that observer's own send count.

* **Turn clock.** Each completed turn advances one tick. Use $a=b=1$.
* **Receipt clock.** Count each incoming payment from another worker as one tick. Exclude laboratory grants. Write $r_j$ for the measured return fraction on calls to the external worker $j$. The tick counts per turn are $r_{96}+r_0+r$ at A and $1/r+r_{35}+r_{37}=3$ at B. Thus $a=1/(r_{96}+r_0+r)$ and $b=1/3$.

These are ratios of totals over closed intervals on the respective books. Reading either as a steady frequency is a calibration assumption. The replay recovers the checked rates from the [work matrix](FRAMES.md#the-response-used-for-the-prediction). For a centre's three links $i,j,l$, eliminating the branches gives the diagonal matrix of return rates plus one rank-one term. Hence $G_{ii}-G_{ij}G_{il}/G_{jl}$ returns the branch coefficient on $i$. The replay uses this identity for the four external return rates and A’s calls to B, checks the corresponding five-link matrix and uses turn balance for the incoming calls from A at B.

## A test that also constructs the directions

Use the [stereographic coordinates](OPTICAL.md#can-the-two-surveys-actually-be-realized) of the two surveys. At either observer put the shared incoming ray at infinity. The external survey coordinates are $-w/R,(1-w)/R$, with $R>0$ and positive imaginary part for $w$ throughout. The two corresponding local coordinates are $-t/h,(1-t)/h$ with fixed $h>0,t\in\mathbb C$. The local to survey transformation sends $z$ to $(hz+t-w)/R$. It multiplies the shared incoming frequency by $h/R$.

The outgoing survey ray now has coordinate $\zeta$ with $|\zeta|=k$. Locally its coordinate is $(w-t+R\zeta)/h$. Define
$$
 X^2=h^2+|w-t+R\zeta|^2,\qquad s=2h^2/X^2.
$$
Here $s$ is one minus the cosine of the **local** angle between the shared incoming and outgoing propagation directions. These directions are parallel to the travel of the signal, so reversal gives $s=2$.

Let $P=R_A R_B$ and $m=r a h_A/(b h_B)$. The two survey incoming frequencies have product $ab h_A h_B/P$. Their null inner product must equal $ra^2s_A$ at A and $b^2s_B/r$ at B. This requires the two squared values of $X$ to be
$$
 T_A=(1+k^2)Pm,\qquad T_B=(1+k^2)P/m.
$$
With $q=|w-t|^2>0$, the local test for either target $T$ is
$$
 C=\frac{T-h^2-q-R^2k^2}{2kR\sqrt q},\qquad |C|\le1.
$$
It suffices to take $\zeta=k(w-t)(C+i\sqrt{1-C^2})/\sqrt q$. To assemble a common survey, first choose two propagation directions separated by $\theta$. At each receiver rotate its survey so its incoming ray points along the assigned signal. A rotation about that ray places its chosen outgoing ray along the other signal. This works independently at both receivers. The inner products just imposed then force each outgoing frequency to match the frequency of the same signal at reception.

## How small a departure suffices?

The signs below are those of the survey dot products of the incoming shared ray against the two external rays in order 96, 0 at A and 35, 37 at B. Each row keeps these signs and both handedness choices fixed across all seven schedules. Each clock fit here uses its own pair of fixed local skies. The [replay](bend.py) gives the chosen rational $h,t$ and verifies all fourteen direction tests per fit with rational enclosures. The fits were selected numerically on the same records.

| Survey signs at A and B | Clock | $k$ | Departure below, radians |
|---|---|---:|---:|
| `++ --` | Turns | 0.00015 | 0.00030 |
| `++ +-` | Either | 0.00026 | 0.00052 |
| `++ ++` | Either | 0.00040 | 0.00080 |

## A measurement that would distinguish the clocks

Give **both** observers the same regular face, with the three local cosines $1/\sqrt5$. In the coordinates above choose $h^2=(1-1/\sqrt5)/2$ and $t=1/2-i\sqrt{1/4+1/(2\sqrt5)}$. Use survey signs `-- --` throughout. Both clocks fit for every fixed $k$ between $3/5$ and $1$, including survey directions at right angles. The replay tests the endpoints. For each fixed sky and clock, $C$ has the form $u/k+vk$ with constants $u,v$, so $C^2$ is convex for $k>0$. The endpoint checks suffice.

At A the equations give
$$
 s_A=\frac{2 h_A h_B}{1+k^2}\frac{b/a}{Pr}.
$$
The shared return fraction is $658/1357$ on F and G. The ratio $s_A(\mathrm G)/s_A(\mathrm F)$ therefore depends only on the survey product ratio $P_\mathrm F/P_\mathrm G$ and the change in $b/a$. With one choice of $k$ kept fixed the results are independent of its value.

| Clock | $s_A(\mathrm G)/s_A(\mathrm F)$ rounded down within $10^{-8}$ |
|---|---:|
| Turns | 0.99994954 |
| Receipts | 1.00002347 |

A directional instrument at 33 able to resolve the sign of this change would separate these two accounts under the stated assumptions. The payment books give the counts. They leave this directional comparison open.

Run `python3 -IBS bend.py` in this directory.
