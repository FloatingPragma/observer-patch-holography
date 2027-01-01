# Two paths through the same square

**2a and 2b · Two bounded Level 202 placements.** In the [paired experiment](../../../half_step/README.md), two distinct wave propagators reproduce every transition probability over 14 receipts. With the intermediate outcome recorded both reproduce the whole two-step census. Can an observer retain just one square in the analysis and treat its two paths as coherent?

**No, for a common lossless unitary on the nine reports.** The endpoint counts force zero coherence in this two-path input to the last step, whatever phases that unitary uses. The [earlier test](../three_answers/README.md) addressed continuous reversible diffusion. A discrete classical walk continues to explain all the counts.

## The measured comparison

W, P and Z select every window starting with [squared circulation](../../README.md) 10 then 2. On each placement N independently reads a start $x=(1,0)$ followed by $i=(0,1)$ or $j=(2,1)$, **192 of each**. Fourteen N receipts later the nine reports in lexicographic order occur

$$
(44,68,44,32,8,32,44,68,44).
$$

All 384 cases agree in distribution with the equal mixture of the two measured one-step columns. For example **32 return to square 10**. Both symmetric wave models below would instead give **64** if a measurement of square 2 alone preserved the superposition. Their incoming amplitudes to the two paths are equal, as are their return amplitudes. The return probability would be twice $4/48$.

This is a retrospective comparison on two repetitions of a programmed census. The observer books distinguish the paths. Pooling them after the fact does not implement the proposed coherent measurement.

## Why arbitrary phases cannot hide the difference

Assume the input conditioned on 10 then 2 is supported on the two reports, has populations $1/2,1/2$ and off-diagonal entry $h$. Use a fixed unitary continuation $U$ with one amplitude per terminal report and $|U_{zk}|^2=T_{zk}$ from the measured one-step table. Set $c_z=U_{zi}\overline{U_{zj}}$. Orthogonality gives $\sum_z c_z=0$. The change from the equal mixture is $2\operatorname{Re}(h c_z)$.

The nine lengths $48|c_z|$ take the value 1 once, 4 four times and $2\sqrt7$ four times. Every signed sum has absolute value at least 1, as the [reader](check.py) checks exactly. If $h\ne0$, rotate all $c_z$ by its phase. Vanishing changes would require all nine rotated numbers to be imaginary and sum to zero, contradicting that bound.

In fact the total variation change is at least $|h|/48$. Give each length the sign of its rotated imaginary part, either sign at zero. The imaginary parts sum to zero and each length differs from the absolute imaginary part by at most the absolute real part. For a pure balanced input at least **4 out of 384** counts must move. Hidden output channels, a continuation that depends on the path record or mixing different propagators can evade the argument.

## Two exact wave controls

Using the [orthogonal projections](../../../half_step/PROOF.md#at-the-enrolled-cuts), take

$$
U=J+aQ_A+bQ_B+c(Q_{A+B}+Q_{A-B})
$$

with unit complex phases. To match the three off-diagonal classes, require the squared moduli of

$$
(1+2a-b-2c,\ 1-a+2b-2c,\ 1-a-b+c)
$$

to equal $81(7,1,4)/48$. Unitarity fixes the remaining diagonal probability. Resolving the nine labels after each step then gives the measured triple probabilities by multiplication.

The replay certifies two exact solutions. Write each phase as $\pm(1+it)/(1-it)$. For the residual vector $F$ of the three equations and inverse Jacobian $B$ at each listed rational centre, the map $t\mapsto t-BF(t)$ moves the centre by less than half the cube radius $10^{-8}$ in maximum norm. The phase derivatives have magnitudes at most 2 and 4. Each squared modulus thus has second partials bounded by $2(4^2+6\cdot8)=128$. The reader checks $9\cdot128\|B\|_\infty 10^{-8}<1/2$, giving a contraction of each cube into itself.

With **no intermediate record** the predicted return probability $|1+2a^2+2b^2+4c^2|^2/81$ lies in **0.0915–0.0916** or **0.3867–0.3868**, respectively. The expression changes by at most eight cube radii. The observed return with all intermediate records, regardless of their value, is **420/2,304**. Distinguishing the two wave descriptions requires a physical operation preserving alternatives until recombination. The recorded comparison supplies neither that operation nor a physical frequency.

Run `python3 -IBS check.py` here to verify the archives, score both placements and check the bounds with rational arithmetic.
