# Can the two columns calibrate their own exposure?

[Fold instrument](../PROBES.md) · [Reader](pulse.py) · [Replay and control](test_pulse.py) · [Register experiment](README.md)

**2a · Observer measurements.** Given a marked signed unit command at port 0 and Fold's calibrated generator, the five ring readings of probe 1 constrain its signed exposure $t$ to a narrow interval if $|t|\le4{,}600{,}250$. They predict every bin of probe 0. Just beyond that bound a second exposure gives the entire same record. A single additional comparison separates the two. The final law remains open.

These are effective command parameters. In general the generator is linear in strength. Unknown strength and hold can trade exactly. No inference here assigns elapsed time to a journal addition.

## Two frequencies from one question

Use the [original deliveries](../records/results.json) on both screens. Every home receives the same aligned pair for each page. All 680 pages per sphere reduce to two distinct words. This check is retrospective. The repeated copies supply no independent precision.

In the second column read the entries $y_j$ in order $(1,7,10,11,5)$. Their positive orientation gives $(4095,53,0,0,-53)$. Reflection $j\mapsto-j$ gives the other sign. Before rounding, the cyclic part of [the generator](../instrument.py) sends the component at $j$ forward with coefficient one and backward with coefficient minus one. The equal push cancels in each nonconstant Fourier sum. With $G=4096$, $a=2\pi/5$ and $\omega_k=2\sin(ka)$, the initial sum is one and its derivative is $i\omega_k$ times itself. Thus
$$
 \left|G^{-1}\sum_j y_j e^{ikaj}-e^{i\omega_k t}\right|
 \le 5/(2G),\qquad k=1,2.
$$
The ratio $\omega_1/\omega_2=\phi$ comes from the same five slots. We do not assume the configured value of $P$ to evaluate the phases.

For the constant part let $b=\sqrt{12}$. The sum of the twelve angular entries and the scalar entry start at $(1,0)$ and obey $u'=-12v,\ v'=u$. Thus each angular slot gains $d=(\cos(bt)-1)/12$ and each scalar is $\sin(bt)/b$. The first column adds $d$ to its initial angular vector. The second adds $d$ to the moving ring
$$
 (1+2\cos(\omega_1t-ja)+2\cos(\omega_2t-2ja))/5
$$
with zeros off that ring. A separate ball matrix exponential checks every used bin at both settings and both strengths.

## Exhausting the alternatives

Orient the measured word as above and put $h=(y_1-y_4)/(2G)=53/G$. The [interval calculation](pulse.py) bounds the distance from each measured Fourier sum to $e^{i\omega_k h}$ plus its rounding allowance by less than $2\sin(0.001/2)$. Therefore
$$
 |\omega_1(t-h)-2\pi m|<0.001,\qquad
 |\omega_2(t-h)-2\pi n|<0.001
$$
for integers $m,n$. The bound on $|t|$ gives $|m|<1{,}392{,}637$. For $\lambda=1/\phi$, a necessary condition is $|\lambda m-n|<(1+\lambda)/(2000\pi)$. Replacing $\lambda$ by $61803398875/10^{11}$ with error below $10^{-11}$ still puts the distance to the nearest integer below $0.0003$. The integer filter includes both signs. For every remaining nonzero wrap the reader covers its full possible time interval with real balls and excludes at least one measured ring bin on every piece. An unresolved interval fails the check. No scalar is used.

On the zero wrap the measured ring gives $|Gt-53|<1/4$. The centre fits, and the entire interval rounds to first column $(4096,0,\ldots,0,53)$. Reflection negates the scalar. The configured $P-\phi$ lies inside the interval. This comparison does not select the value of $P$.

## A second setting and a way to tell

At $t=4{,}600{,}250.46426$ the same positive word returns at wrap $1{,}392{,}637$. Negating $t$ reproduces the other word. The long exposure is a deliberately different apparatus setting found by numerical search. The [full replay](test_pulse.py) then changes the setting to $\phi+t$ throughout all 136 releases on each sphere. The uncompressed delivery bytes including questions, both authors and every arrival index agree with the original archive. The configured setting is outside these packets.

At the same marked seam let both authors issue a half-strength command and settle publication again. The first entry of the first column reads **4096** at the original hold and **3413** at the long hold, on both signs at every home. The control distinguishes this pair. It does not remove every possible recurrence. Ordinary questions always start with fresh columns. Changing a wait between them never enters the contest or the update once the history and order are held fixed.
