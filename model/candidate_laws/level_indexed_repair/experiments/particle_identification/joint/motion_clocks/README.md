# Can two reception intervals identify a moving source?

**Two fixed listeners saw the same two emissions. Their interval difference could be zero, +4 or −4 common pilot beats while the emitter and routes stayed fixed.** A change of one resident at a relay accounted for the difference. The receiver books identify the pulses and match their pilot clocks over twelve beats. To use these intervals as a distance measurement, observers also need a bound on changes in propagation and relay delay. [Native books](books.json.gz) · [Independent scoring](read.py)

## The four readings

**2a and 2b · Prepared Level 202 reference law.** At its own receipt credits **1 and 3**, emitter X = 32670726 paid distributor 32670721 through the same contact. The two emissions bore different delivered marks. The distributor received each payment before sending copies to both sides. Each listener received both from its own fixed relay. The complete emitter book was identical across the four relay choices. Permuting the marks preserved the result. Removing all marks preserved each payment and its order; source identification on this last control uses the enrolled route and its bilateral books.

Separate pilot P = 33360896 received twelve payments from 33360903. On each such credit it paid **both** listeners. Each listener therefore dates a science receipt by counting how many of its own P receipts precede it. This is a one-for-one reference between the listener clocks at the twelve matched pilot events. Eight science-off books independently give twelve receipts from P and none from the science relays. Funding, physical contacts and service opportunities are matched across the two-emission arms.

| Left and right relay | Pilot beats between the science receipts at 33363969 | Pilot beats between them at 32674305 | Left minus right |
|---|---:|---:|---:|
| Both fast | 3 | 3 | 0 |
| Left slow | 7 | 3 | +4 |
| Right slow | 3 | 7 | −4 |
| Both slow | 7 | 7 | 0 |

Both first pulses arrive between pilot beats two and three. A fast relay begins with three residents. A slow relay begins with two, balanced by one unit at a spectator. After the fifth pilot, both relays attempt the same three payments. A fast relay can make the third payment to the listener. A slow relay has already spent down to its last unit and cannot. After pilot nine **both** relays receive one more grant and one opportunity to pay. The slow relay now pays its listener. Neither source assignment nor any service permission depended on the observations. On the listeners' full receipt clocks the first science readings are both at credit three; the second is at credit seven or eleven. The pilot beats also let a listener date its arrival without using the science receipt as a clock tick.

## What would establish displacement?

Let two emissions by one identified source occur at positions $x_1,x_2$ in a calibrated stationary distance geometry. Let $a,b$ be fixed landmarks. Suppose the pulses follow direct paths at one measured speed $c$ in the same time convention. Per-listener constant delays and independent constant clock offsets may be unknown. Convert both listeners' intervals to the same time unit using calibrated rates. Then

$$
c(\Delta t_A-\Delta t_B)=
[d(x_2,a)-d(x_1,a)]-[d(x_2,b)-d(x_1,b)] .
$$

The unknown emission interval cancels. Each bracket has magnitude at most $d(x_1,x_2)$ by the triangle inequality. Thus **$d(x_1,x_2)\ge c|\Delta t_A-\Delta t_B|/2$**. Equality holds for emissions on the baseline segment between the landmarks in an ordinary collinear geometry. Positions on an extension beyond both landmarks need not be resolved. With a bound $\epsilon$ in time units on the **combined differential timing error**, the lower bound becomes $c\max(0,|\Delta t_A-\Delta t_B|-\epsilon)/2$. Separate fixed clock offsets never enter this subtraction. Variable one-way delays do.

For a concrete ambiguity, set $c=1$ and put ideal landmarks at 0 and 10. A source at 5 emitting at time $-5/2$ reaches both at time $5/2$. Emitting again at time $5/2$ from position 7 gives arrival intervals $(7,3)$; position 3 gives $(3,7)$. These are exactly the two nonzero listener tables, with each arrival inside its observed pilot window. This is a moving-source reconstruction of those listener readings alone. The stationary native apparatus has independent source and relay tickets that identify how those same readings arose.

Here the first and second source contacts and both three-contact paths are the same. A stationary-layout account gives the observed intervals by the recorded wait at the relay. If the pilot period were independently calibrated and uniform, even the unknown phase inside each one-beat reception window could change the signed interval difference by at most two beats. The two four-beat shams therefore survive that quantization uncertainty. The native pilot establishes the discrete rate correspondence on this apparatus. No conversion to proper time, direct range, a moving material source or a physical value of $c$ was acquired. Establishing those path and landmark premises on the same emissions is what would allow a positive geometric motion inference. The signed collective handoff and the single-unit transfer between priced landmarks establish movement at named contacts. [Collective field control](../collective_field/README.md) · [Directly located work](../../families/flags/small/README.md) · [Earlier single-receiver clock control](../frequency/clocks/README.md)

Run `python3 -IBS read.py` here. Run `python3 -IB acquire.py` for fresh native acquisition with NumPy and a C compiler. All 24 two-emission histories and eight blanks reproduced on physical collars five and nine with both receiving priorities. [Registered protocol](PLAN.md)
