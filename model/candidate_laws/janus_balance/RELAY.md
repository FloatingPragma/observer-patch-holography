# Can the sender subtract a wait at the relay?

Home 0 sends three marks to home 1. Its third echo takes two sender steps for prompt reflection and three when home 1 holds the reply. The readings of home 1 recover the extra step. After subtraction the two round trips agree. Giving home 1 an extra turn instead breaks a reserved clock comparison.

This is a Janus Balance apparatus test. The reference candidate is Janus and the final law remains open. [Plan](CLOCK_PLAN.md#2a-and-2b--separating-local-dwell-on-a-round-trip) · [Service and reader](relay.py) · [Tests](test_relay.py)

## 1 · What crosses the contact

The [ten pairs](relay.py) cover the 20 home screen. A mark reverses the port tag on both outlets of a comparison without changing the decision probabilities. This transports a chosen signal. It makes no claim that a particle has travelled. A relay reads a mark only after receiving the previous page. Prompt reflection marks its own next available reply. In the delayed preparation it holds the second and third marks until one more complete set of arrivals. With no launch there are no reflections. The control also checks a gap in the sequence and three service orders.

The sender uses the word $(0,1)$, the relay $(8,9)$. They advance once per local receipt of a complete set of previous reports, even with no marks. The clocks therefore move while the relay waits. The extra-turn control advances the relay twice when it receives the third mark. The trigger rule is part of the apparatus. It enforces regular steps in a particular local record count.

## 2a · Read a dial without the page number

Use question and input port 0 on the sender and 8 on the relay. Each is perpendicular to its rotation axis. Let $w$ be the decision on the page and $e$ the orientation of its port tag. Read the opening decision and thereafter $e_{\rm old}w_{\rm old}w$. This compensates both the mark and the reset. For $n$ detector steps and starting offset $t$, its mean is

$$
m_t(n)=\cos((n-t)\alpha),\qquad \cos\alpha=-3/5 .
$$

Use the [stationary reference obtained by averaging question 5](MODULAR.md) on each side. The two words project that question onto different combinations of the port axes, $(u_5+u_4)/2$ and $(u_5-u_4)/2$ respectively. Their logarithmic gaps are $L_A=2.517006\ldots$ and $L_B=1.168455\ldots$. The principal modular step magnitudes are $a=\alpha/L_A=0.879735\ldots$ and $b=\alpha/L_B=1.895065\ldots$. The step ratio $b/a$ is about 2.15413. This comparison uses specified reference choices and the principal turns. The phase data alone do not select them.

Each home identifies a marker by the two addresses, direction of travel and ordinal of the mark in the corresponding stream. The apparatus preserves order. For each of the three marks, group the four readings at launch, relay receipt, reflection and sender return. Only send the sign totals to the [decoder](relay.py). It receives no page number, simulated travel time or intervention label. The source and relay books identify the relevant events before pooling. This tests replicated readings at the listed pairs. There is no single-shot identification of a step.

## 2b · Clock transfer and dwell

The [first receipts](relay.json) cover 960 complete books. For each arm and offset there are 160 books and ten pairs per book. Use offsets 0 and 1. For a stable count from 0 to 5 admit every value whose two predicted means fit both totals. The simultaneous 95 percent radius for 72 means is $\sqrt{2\log(144/0.05)/1600}=0.09979$ rounded up, assuming independent tickets. No independence across readings of one pair is needed. The smallest maximum-coordinate separation of two different templates is 0.2432. The largest observed error is 0.04625. Each of the 36 readings has just one admissible stable count.

| Protocol | First mark | Second mark | Third mark held back |
|---|---|---|---|
| Prompt | 0, 1, 1, 2 | 1, 2, 2, 3 | 2, 3, 3, 4 |
| Added wait | 0, 1, 1, 2 | 1, 2, 3, 4 | 2, 3, 4, 5 |
| Extra turn | 0, 1, 1, 2 | 1, 2, 2, 3 | 2, 4, 4, 4 |

For a mark write $(x,y,z,v)$ for the four counts. At launch and relay receipt the first two pairs $(ax,by)$ give slope $b/a$ and offset $b$. This is an affine transfer for matched marks. The offset includes travel to the relay. Absolute synchronization is not inferred. The [cross multiplication check](../../../Lean/Time/ClockComparison.lean#L168) predicts $y=3$ at $x=2$ without fitting the last mark. It succeeds in the first two arms. The extra turn gives 4 and fails. Subtract the wait only where the transfer passes,

$$
a(v-x)-\frac{a}{b}\,b(z-y)=2a.
$$

This is an operational round trip in the specified modular convention. The relay can distinguish waiting through an extra set of arrivals from responding immediately.

## What if repetitions differ?

Two noisy means can also fit a mixture. For example, putting one percent of the weight on another count moves either mean by at most 0.02. The [follow-up](CLOCK_PLAN.md#a-check-without-assuming-one-count-across-repetitions) reserved each target before generating [2,880 new books](offsets.json). Each book uses one offset throughout, from 0 to 5. The detector now applies its word twice per movement and twice per offset, including in the extra-turn control. This increases the smallest probability of seeing a negative compensated sign when the count differs.

For a target $t$ the probability of a negative sign at that offset is

$$
\mathbb E[(1-\cos(2\alpha(N-t)))/2]\ge (1936/15625)\Pr(N\ne t).
$$

The [exact minimum](test_relay.py) is over the five possible nonzero absolute differences. No adverse sign occurred at any of the 36 reserved targets in 1,600 readings each. For every other offset there was an adverse sign. At simultaneous 95 percent coverage, an upper bound on the disagreement probability for each event is

$$
\frac{1-(0.05/36)^{1/1600}}{1936/15625}<0.03312.
$$

This bound assumes independent repetitions with the same count law across offsets, conditional calibration and the stated finite support. The scheduled marks do not use the detector signs. It bounds individual mismatch frequencies. Agreement of a whole path requires a joint test. Arbitrarily late near-recurrences are outside this bound.

## What the subtraction cannot do

The delivery rule still combines sending, transport and receiving within each step. A channel with a travel contribution $f$ and processing contribution $p$ has the same measured delay as one with $f+\delta,p-\delta$ whenever both stay nonnegative and their sum and delivery order stay fixed. No intermediate record distinguishes them. The protocol supplies the advance on a completed set of receipts. Removing the *extra observed wait* therefore does not identify a bare propagation speed, an independent proper-time standard, spatial depth or gravity. A local comparison inside the service, calibrated independently of the link, would be needed to split that residual delay.
