# A second neutral measures the delivered action

**2a · Plan and answer.** Keep the BD opening and the number of exposures on every edge fixed. Move a phase sequence from before to after the first split. Predict the odd reading on an independently filled AC pair from a signed comparison at the split. Test the prediction on separate copies with no intervening measurement. The two settings deliver **all or none** of the selected odd action to AC. For a sharp D opening the final joint site counts are identically distributed in both settings. A fair extra phase choice, pooled without its result, removes the difference.

**2b · Scope.** These are simulated follow-ups on the [registered fork and fields](README.md#which-records-are-compared) of Holographic World 204, v5 job `20261216-v5-r13952-02`, Level 202, shot 0. D is the archived sharp answer. [The receipt](load.json) binds the manifest, site extract and word list by SHA-256. Each comparison uses the named homes' ordered writes. The exchange coefficient is $k=\pi/4$ in the [declared release generator](../../../../../SPEC.md#release-and-detection). No proper duration, energy in joules or identification of cells with spatial volumes follows.

## Two independently filled pairs

Use the [seven-edge tree](path.py) and its preparation including HY. After clearing U,T, the second neutral waits at Y and H holds a positive label. Take two HY turns and require the recorded field to change from 0 to $-1$. This exchanges the neutral with that label. The one-pass probability including the clearing steps is 0.999548384 for all nine positive-label inputs. Keep H parked until the receiver is prepared.

1. Use D directly. On another bank start with D and apply the **first** 64-round list in [the radial receipt](receipt.json). Select XZ by asking the other six homes for vacancy. On success route X,Z to D,B by two completed transpositions preserving their relative phase. No sharp measurement distinguishes the two selected alternatives. Failures count zero. Both use the eight-site one-neutral rule through selection. The second bank reuses the recorded contact list with sharp D as its input.
2. On the loaded trials move the H neutral through T,U,C to A by two turns per edge. The field on TH stays $-2$. Put $b=(1,1)/\sqrt2$ on AC by the [two empty-helper tests](../sky/sky.py) with X as helper. Both succeed together with probability $1/2$ independent of the DB input. Count failures without retry. On successful branches all remaining seats are empty, and the eight-site fields stay $(0,0,0,0,1,0,-1)$. The source is never reset.
3. Compare DB and AC on this **two-neutral** extension. Let $R$ be one DB turn and $Q$ one DB turn and three AC turns. The split $M$ is the like-member paired move between DB and AC compiled as ten enrolled visits. In time order use either **send** $Q,M$ or **keep** $M,Q$. On one bank at this boundary record
   $J=-(n_D-n_B)(n_A-n_C)$ after three additional AC turns. Thus $J$ reads $-Z\otimes Y$ for one neutral on each pair and zero on either double occupancy of a pair. On the held bank omit this read and finish with $M,R$ in both settings. The 25-turn words use identical visit counts. Read the AC sign locally by the 16-turn X analyzer on ACXZ, with minus at C or Z. All these releases use the same finite tree, with only the named link exposed per turn. The calibration and the control use separate copies.

## Exact transfer and prediction

Write $d=(1,-1)/\sqrt2$, $P=|d\rangle\langle d|$. On one neutral the excess of a pair generator over its fixed electric term is $2kP$. On two occupied sites in the same pair the swap fixes the placement and that excess is zero. The [calculation](load.py) evaluates all 28 two-neutral words of the registered generator, keeping both alternatives in every exchange.

Let $e_0=d b$, $e_1=b d$ in DB,AC order. On their span $M=tI+\bar t S$ with $t=(1-i)/2$ and $S$ interchanging $e_0,e_1$. Indeed $e_0+e_1$ occupies like members and is fixed. The opposite-member difference $e_0-e_1$ acquires $t^2-\bar t^2=-i$. Also $Q=\mathrm{diag}(-i,i)$ there. On $bb$ the split gives equal real coefficients $1/2$ on $bb,dd$ and coefficient $i/2$ on each of the two same-pair placements. All four terms are fixed by $Q$, and $M^2$ restores $bb$. Consequently
$$
\begin{array}{c|cc}
\text{opening}&\text{send}&\text{keep}\\ \hline
bb&bb&bb\\
db&-i\,bd&i\,db
\end{array}
$$
for the complete words. Thus the comparison is valid on every input on DB, including mixtures and coherences. The send setting maps $x b+y d$ on DB to $x b-i y d$ on AC with DB fixed at $b$. The keep setting leaves AC fixed at $b$. The transfer preserves coherences even against an untouched reference by linearity. The selected opening odd weight $p$ is preserved in the summed price at the two ends. AC receives $2kp$ or zero. Sharp D or B gives $p=1/2$, so both outputs place one neutral in each pair with probability $1/4$ on each of the four site combinations. A reader of the primary tag and terminal occupations alone predicts no difference.

At the split the two odd alternatives are $(e_0\pm i e_1)/\sqrt2$ up to overall phase. The signed comparison has expectation $\pm1$ there. It couples $bb$ only to $dd$ with an imaginary coefficient, giving zero on the even contribution. Hence $EJ=\pm p$, and the subsequent AC odd probability is $(p+EJ)/2$. Including all failures, let $a$ be the initial odd frequency per offer measured by routing DB to the vacant AC analyzer without filling the load. Let $j$ be the signed mean per offer on the loaded split bank. The forecast per offer is **$a/4+j/2$**, since half of the independent load preparations succeed. Inserting another $Q$ at the split on a fair half of copies interchanges the two outputs' odd probabilities. The pooled answer is $a/4$ for each setting.

| Opening | Setting | Forecast | Held AC odd | Fair extra phase |
|---|---|---:|---:|---:|
| D | Send | .249894 | .249682 | .124963 |
| D | Keep | .000202 | 0 | .125397 |
| First word, XZ | Send | .059856 | .060002 | .029973 |
| First word, XZ | Keep | −.000099 | 0 | .029995 |

Each of 14 independent direct count draws uses $N=2^{22}$ offers. The first three entries of each count array record stock failure, failed pair selection and failed load preparation. The signed estimate is left unclipped. Simultaneous Hoeffding errors are at most $\epsilon=\sqrt{\log(28/10^{-6})/(2N)}$ for indicators and $2\epsilon$ for signed means except with probability $10^{-6}$. Allow $2.25\epsilon=0.003217$ for each forecast minus held reading.

**What transfers.** The XZ trial measures a term of the original one-neutral operator. For any pair $j$ the empty-other-homes guard followed by the send circuit has unconditional AC odd effect $|d_j\rangle\langle d_j|/2$ given successful stock clearing. Uniform selection over four pairs and multiplication by $16k$ recovers the summed price. After any of [the angular analysis words](path.py), weighting these four reports by the selected high-bit sign gives the corresponding signed odd price with the same multiplier. The load responds to a calibrated exchange action while the opening records stay fixed. The two carriers are indistinguishable, so no individual stock trajectory is assigned. Conservation here is at the completed word boundaries. For a pure $bb$ input the summed excess rises from zero to $k$ at the split and returns to zero. The controller and its work cannot be ignored in an energy balance. The intervention establishes a routable response on a prepared reader. The geometric location and stress associated with it remain to be established.

From the repository root, run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scatter
.venv/bin/python -B -W error -m "$m.load"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_load"
```

[The independent check](test_load.py) uses the six two-site placements on DBAC and exact binary rational arithmetic, then verifies the receipt.
