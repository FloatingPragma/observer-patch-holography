# Can one set of amplitudes predict a held aperture pair?

Observer 160 recorded **2 arrivals in 12 launches** with apertures A and C open. A single fixed complex amplitude from each mouth into one detected mode, calibrated on the three singles and the other two pairs, predicts **0 or 4**. The detector resolved both predictions in separate controls. Each fraction is the exact rate over the twelve equally enrolled, deterministic preparations. This tests whether one phase-stable output can reproduce those rates. [Held comparison](PLAN.md) · [Bilateral books](books.json.gz) · [Independent readings](readings.json)

[Delayed shutters](late_choice/README.md) reproduce every paid word when the choice follows the source payment. The same records show how 13 earlier hit bits can imitate a phase contrast if the test holds the shutter setting fixed between launches.

## 2a · The held reading

On the [six-entrance Level 202 guide](../angular_aperture/README.md), fund the same source 1940 once for each of six sector settings and two circulation senses. The first payment is always 1940→2035. The three tested mouths A, B and C are stations 2011, 2030 and 2019. The other three mouths stay closed. An independent vacancy at 2038 absorbs one approach to each tested mouth. Each open mouth forwards a single arrival. A closed mouth retains it. These are separate sharp route preparations with equal enrollment.

Observer 160 hears its closing payment from 167 on **credit 2** if the signal from 417 arrived, and on **credit 1** otherwise. The clock payer is funded after the flight clears. Every trial thus has a receipt, including eight no-launch blanks. Each of the 108 funded paths agrees exactly with its independently archived all-open path up to the first absorbing station or the detector. The detector uses its own receipts. No elapsed travel time is inferred from the number of transfers.

| Open mouths | Arrivals / 12 |
| --- | ---: |
| None | 0 |
| A alone, B alone, C alone | 1 each |
| A+B, B+C (calibration) | 2 each |
| **A+C (held)** | **2** |
| A+B+C (held) | 3 |
| A+C, vacancy at 2038 filled (control) | 4 |

## Which interference description fits?

Let $P_S$ be the observed fraction for openings $S$. A fixed coherent scalar description assigns one amplitude $a_i$ to each mouth and predicts $P_S=|\sum_{i\in S}a_i|^2$. This assumes that the shutters remove their respective contributions and leave the others' amplitude and phase fixed. The singles give $|a_i|^2=q=1/12$. The calibration pairs both give $2q$, so $\operatorname{Re}(a_A^*a_B)=\operatorname{Re}(a_B^*a_C)=0$. As vectors in the real and imaginary plane, A and C must both lie on the line perpendicular to B. Their equally long amplitudes therefore add or cancel on the held pair. The two predictions are $4q$ and zero. The observed value is $2q$, a gap of **1/6** from either. This inference uses neither an absolute phase reference nor an assigned angle between the mouths.

The test tolerates imperfect calibration. Write $c_{ij}=(P_{ij}-P_i-P_j)/(2\sqrt{P_iP_j})$. For three scalar phasors, the cosine addition identity gives $c_{AC}=c_{AB}c_{BC}\pm\sqrt{(1-c_{AB}^2)(1-c_{BC}^2)}$. Even if both calibrated cross terms have magnitude as large as 0.1, the held term must have magnitude at least 0.98. Its measured value here is zero. A laboratory that randomly samples twelve independent launches faces a different inference. At a true rate of 1/3, the probability of seeing exactly two arrivals in twelve is about 12.7%. An application to sampled data needs uncertainty bounds on both the calibration and the held rate.

The measurements also bound the contribution of one fixed complex amplitude triple when other responses may be mixed in incoherently. Here a fixed triple permits an overall scale or phase common to its three amplitudes. Form the real Gram matrix with $G_{ii}=P_i$ and $G_{ij}=(P_{ij}-P_i-P_j)/2$. Here $G=qI_3$, and summing its entries gives the measured all-open rate. The triple contributes a positive matrix $H$ of real rank at most two. The remaining intensity gives $G-H\succeq 0$, so each nonzero eigenvalue of $H$ is at most $q$. Hence at most **two thirds of the summed single-mouth intensity** can come from one fixed amplitude triple. Independent variations in the three amplitudes can account for the rest, including in a single physical output mode.

The bound is sharp. A mixture with weight 2/3 on three equal-amplitude phasors separated by 120° and weight 1/3 on three parallel phasors reproduces all eight settings. Both triples can use the same contractive output row with three entries $1/2$ and input magnitudes $1/\sqrt{3}$. The actual routed ensemble also accounts for every count. Measurements on an independently coherent launch and a detector coupling to its relative phase remain necessary to establish a spin sign or electromagnetic wave. This comparison narrows the measurement premise for OW-07 and OW-29.

Run `python3 -IBS read.py` to match the contacts and verify the two scalar forecasts and the intensity bound. Run `python3 -IB measure.py` and repeat with `--radius 16` to reproduce the records on both collars.
