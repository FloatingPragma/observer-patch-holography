# Does the recoil measurement give a rest energy?

**The four-bin reading predicts motion. Converting the phase dial directly into the momentum of one relativistic particle fails a separate test.** At observer 228, fit the first two energy gains of the broad lower packet. Even with both the mass and signal speed free, the inferred law predicts a third gain of 0.76514–0.76813. Fresh simulated exchange counts give 0.75581–0.75591. The common zero of energy drops out.

[Counts](readings.json) · [Apparatus and reader](measure.py) · [Planted control](test_shell.py) · [Finite coefficient proof](Shell.lean) · [Recoil at the same site](../recoil_mass/README.md) · [Static source comparison](../../tagged_mass_response/boost_weighing/README.md)

## What is being weighed?

Use the [204-owner packet](../band_drift/README.md) at face 21 of the complete Level 4 sphere, release 20261203-electric-seams-v1, seed 2026120113, run manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. This is a newly prepared simulation on the enrolled contacts. The [Level 202 catalogue](https://ldc.floatingpragma.ai/catalogue.html) reports different formations. No number below is assigned to a catalogue entry.

Keep the tag, compensators, width 5.25 and electric vacuum fixed. Prepare four fresh banks with phase change $j\pi/12$ per short height increment, $j=0,1,2,3$. One exchange exposure is calibrated by the isolated switch. Read the exchange-odd projector $(1-S)/2$ for the full stock exchange with its electric write. This is a supplied analyzer. Choose one of the three disjoint bond matchings uniformly per trial. Sum the odd probabilities over possible locations of the single tag. A bond with real launch amplitudes $u,v$, height step $h=1,2$ and electric overlap $F$ contributes

$$
  (u^2+v^2-2uvF\cos(hj\pi/12))/6
$$

to the mean $P_j$, the factor three coming from the setting choice. Each matching covers the packet. The electric record is traced over. This measures the expectation of the exchange part of the generator by its odd outcomes. The imprint preserves the location probabilities and every diagonal cost, including that of the compensators. Its mean gain is $K_j=3(P_j-P_0)$ in exchange units. This is a work comparison on arrival at the dial setting, with no assumption of a sharp energy or of a conserved physical momentum. It requires no long wait for a field recurrence.

## A test with two adjustable constants

Suppose the imprints give equally spaced momenta $jp_1$ and these gains are those of one rest energy $E_0$ on a relativistic shell. Then $(E_0+K_j)^2=E_0^2+(cjp_1)^2$. Thus

$$
 \frac{j^2}{K_j}=A K_j+D,\qquad A=\frac{1}{(cp_1)^2},\qquad D=2E_0 A .
$$

Two positive gains determine the line. Freeze it before using the third bank. The forecast is $18/(D+\sqrt{D^2+36A})$. This test leaves even the conversion of dial units to momentum free. A synthetic shell with $E_0=0.6$ and $cp_1=0.25$ passes at two different baseline probabilities.

| Change from upper in thirds of charge | Third gain from the first two | Third gain from new counts |
|---|---:|---:|
| −3 (lower or double) | 0.76514–0.76813 | 0.75581–0.75591 |
| +1 (colour) | 0.78043–0.78343 | 0.77103–0.77113 |
| 0 (vacancy) | 0.78242–0.78542 | 0.77295–0.77305 |

The intervals round out. The code simulates $2^{36}$ independent copies per setting by binomial draws. Hoeffding with 16 simultaneous budgets covers the 15 probabilities at 99% under this model. Each gain uses both errors, including that of the common blank. Interval arithmetic encloses the slope, intercept and positive root, without treating two uses of the blank as independent. The numerical allowance of $10^{-10}$ on the probabilities is separate from sampling. An independent check with the earlier phase and mobility readings predicts all nine gain intervals. The equal-charge double adds a constant 24 to the diagonal and uses the same gain law as the lower.

## Could the momentum dial have a hidden zero?

Add one fresh bank at $j=-1$. For an unknown initial momentum, squaring the candidate energy gives $j^2=A K_j^2+D K_j+C_0j$, where $D$ now uses the energy at the initial momentum. Put $P=K_{+1}$ and $M=K_{-1}$. Both are positive here. Subtract and add the two equations to obtain

$$
 |C_0|=\frac{|M-P|[A(M+P)+D]}{A(M^2+P^2)+D(M+P)}
 \le \frac{|M-P|}{\min(M,P)} .
$$

The common baseline cancels from $M-P$. At each setting replace $j^2$ in the numerator of the line test by the interval $j^2\pm j|C_0|$ for $j>0$. For the lower, $|C_0|\le0.000519$. Even this enlarged third-gain range, 0.76321–0.77009, misses the independently counted range. Both controls separate as well. Thus a free offset and an arbitrary constant scale on this dial cannot rescue the interpretation. The counter-only test also accepts a planted shell with nonzero initial momentum.

## Why a change of units cannot repair the exact curve

For this fixed launch the only hop lengths along the ruler are $\delta,2\delta$. The two positive sums of overlap weights $a,b$ give

$$
 K(p)=a(1-\cos(\delta p))+b(1-\cos(2\delta p))
 =B p^2/2-C p^4/24+D_6 p^6/720+O(p^8).
$$

Here $\delta$ absorbs any constant rescaling of the dial. The coefficients $B,C,D_6$ are $(a+4b)\delta^2,(a+16b)\delta^4,(a+64b)\delta^6$. Hence

$$
 25C^2-16BD_6=9(a-16b)^2\delta^8,\qquad BD_6/C^2\le25/16.
$$

By contrast, matching the fourth and sixth powers in $p^2=\alpha K^2+\beta K$ gives $6\alpha B^2=\beta C$ and $30\alpha BC=\beta D_6$. A positive rest energy requires $\beta\ne0$ and therefore $BD_6/C^2=5$. The massless case has a linear cusp at zero. [Lean](Shell.lean) checks the algebraic incompatibility and the three-point necessity. The cosine response, Taylor expansion and physical interpretation are stated here. The quadratic term still gives the response to a small kick. An effective long-wavelength limit, a different packet, a nonlinear relation between dial and measured momentum, and the momentum of the complete material and field system remain separate questions. A finite packet can also average over several momenta.

## Replay

From the repository root, use the research Python environment.

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.kinetic_shell.measure
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/kinetic_shell
~~~
