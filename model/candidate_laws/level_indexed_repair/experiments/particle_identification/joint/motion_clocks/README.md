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

## Timing a traveller that visits both landmarks

On the ordinary free release at bounded Level 202 opening 1503, grant 40, observer 11 paid at local credit 1988, a payment reached 9, and 11 received the returning unit at 1989. On that same flight 9 paid at 1963, the payment reached 11, and 9 received it back at 1964. Both books identify the shared 9 → 2 → 11 transfers. The two tours contain four and six actual transfers respectively. These clocks time the passage of the one mobile surplus through the two landmarks. [Independently replayable free-flight records](../../../transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/face_height/apex_clock/free_paths/README.md)

This record supports a speed bound that tolerates time spent waiting. Suppose a single reference frame independently puts the fixed landmarks at least L apart, the same localized excitation visits the far landmark and returns, and the elapsed time in that frame is at most T. Its path length is at least 2L by the triangle inequality. Its path-averaged speed, including all waits, is at least 2L/T. Each tour gives such a bound with its own elapsed-time calibration. For example, if each successive local credit window is independently known to last at most U in that frame, a departure in one window and a return in the next are at most 2U apart, giving a lower speed bound L/U. No synchronization between the two landmark clocks or prompt optical relay is required for either individual bound. The measured contact counts themselves are not a physical length standard. Establishing a common *coasting speed* for a mass comparison requires more than this lower bound. [Matched-speed mass test](../inertial_work/README.md#weighing-two-moving-targets-without-preparing-rest)

Run `python3 -IBS read.py` here. Run `python3 -IB acquire.py` for fresh native acquisition with NumPy and a C compiler. All 24 two-emission histories and eight blanks reproduced on physical collars five and nine with both receiving priorities. [Registered protocol](PLAN.md)
