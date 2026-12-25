# Can a field reading tell a patch where it is in a cycle?

**Two disjoint patches recovered a phase from their first two readings.** In 68 out of 128 trials both gave a phase and in all 68 their difference was right. A patch can also be quiet. The two readers predicted the next five readings on every trial, including quiet ones. Shifting the alignment at just one home disrupted almost every forecast.

Janus Echo is an experimental relative of Janus, the reference candidate. The final law remains open. This test establishes an internal period in a finite binary field. It supplies the contact chart and matches the local word indices inside each patch. It establishes neither a modular flow nor elapsed proper time.

[Plan](CLOCK_PLAN.md) · [Reader](clocks.py) · [Counts](clocks.json) · [Tests](test_clocks.py) · [Repair and records](README.md)

## 1 · Finding the comparison

Use the [binary recurrence](README.md#settlement-and-response) on 80 homes. From opening signs to the second and third words the maps are respectively $A$ and $A^2+A+I$. Look for products that must be positive in the third word. Using binary arithmetic, solve $(A^2+A+I)v=0$ within four contacts of home 0, and separately of home 58. Each neighbourhood admits exactly one nonzero choice. Radius three gives none. On the 20-home sphere there is no such choice even with full coverage.

The first mask $v$ contains ten authors, and $Av$ contains twenty including those ten. The two sets of twenty for the two centres are disjoint. Each second mask extends four addresses beyond the first radius. A [comparison with the contact names hidden](MATCH.md) tests both footprints. At each entry measure the product of first signs on each mask, encoding negative by one. If the opening pair is $P=(a,b)$, the next pair is $Q=(b,a+b)$ because $A^2v=v+Av$. Both masks annihilate the third column of readings in this comparison. The recurrence then gives the sequence

$$
P,\quad Q,\quad (0,0),\quad Q,\quad P
$$

followed by the same five pairs as long as there are words. The fourth and fifth follow by reflection about the zero. The sixth equals the fifth, so the pair of initial conditions repeats. The experiment has twelve words before the final receipt. No evidence here concerns unbounded duration.

Each nonzero $P$ has period five. For its three choices the first components are rotations of 10001, 01010 or 11011, according to where reading begins. Their sets of rotations are disjoint. The [enumeration](test_clocks.py) gives a bijection from the fifteen active offsets and the quiet case onto all sixteen possible two-pair readings. Four consecutive first components also suffice. Three can give 000 on either a quiet patch or the first sequence starting at offset one. The cycle equals its reversal. Direction comes from the order of the records.

## 2a and 2b · Predictions with the offset hidden

The [reader](clocks.py) receives only two ordered pairs. Starting offsets at the two patches cycle independently through a fixed grid of pairs as specified in the plan. Angles here are positions modulo five. An inactive reading gives no offset. Even random data always decode to some case, so check the entire next five pairs independently of the decoding window.

| Rule or reader | Active at 0, 58 | Correct offsets among active | All five future pairs right among active | Both active | Offset difference right among both |
|---|---:|---:|---:|---:|---:|
| Echo | 87, 97 | 87, 97 | 87, 97 | 68 | 68 |
| Ignore disagreements | 87, 97 | 18, 20 | 0, 0 | 68 | 18 |
| Ordinary poles | 122, 119 | 20, 20 | 0, 0 | 113 | 17 |
| Echo with one home advanced | 117, 118 | 41, 40 | 3, 1 | 109 | 27 |

The controls reuse the same 128 starts. In the last row the first address of each patch contributes the next word instead of the current one. The four-reading decoder agrees on the offset or quiet outcome in all 128 Echo trials at each patch. This consistency check uses overlapping data.

Independent fair opening signs give uniform $P$ since each mask is nonempty and the masks differ. The two patches have independent opening pairs, hence activity rates $3/4$ and joint rate $9/16$. With disagreements ignored each product stays at its opening value. Only a quiet start predicts every next pair. With ordinary poles each later pair is independently uniform, giving $15/16$ apparent activity and conditional perfect forecast probability $1/1024$. All eleven planned fractions lie inside the simultaneous 99 percent Hoeffding radius $\sqrt{\ln(2200)/256}<0.174$ for independent starts. For the controls the active and perfect counts are joint fractions of all starts. No independence of arms is assumed.

## What remains open

The phase uses no simulator steps or installed hand as inputs. But the choice of common word index within a patch and the repeated starting value in the repair matter. The two patches can agree in rate simply because the rule has the same period at both. Changing one opening can change the observed pattern or silence a clock. It cannot change that period. A physical time comparison requires an independent instrument and an explanation of how local intervals change under motion or a source.

## Replay

The [same checks on delivery](README.md#replay) apply. The two implementations agree on all three hashes of fresh page streams at seeds 14388000 through 14388127. The staggered reader reuses the Echo records.

~~~sh
python -B -m model.candidate_laws.janus_echo.clocks
node model/candidate_laws/janus_echo/collider.mjs "$LDC/docs/kernel" --clocks
~~~
