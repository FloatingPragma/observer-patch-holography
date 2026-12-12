# What powers the assisted pulse?

The partners keep both terminal orders of the [assisted experiment](../NOTE.md#can-the-source-also-change-the-outgoing-work). They restore all stocks, then compare field work with and without the prepared oscillation. **All the extra mean work is in the common pulse. The confined mode retains its entire initial excess.** Even with the pulse disabled, the order comparison deposits 7 or 6 units in the confined mode on a blank. An energy-conserving completion must debit the apparatus or another account for this gain.

[Replay](balance.py) · [Balances by order](readings.json) · [Independent oscillator check](test_balance.py) · [Partner and helper records](../STOCK.md)

| Faces | Input excess $H$ | Mean field gain on blank | Mean field gain occupied | Additional work | Occupied minus blank after return |
|---|---:|---:|---:|---:|---:|
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 1/56 | 8.184433 | 8.187308 | 0.00287486 | 0.02073201 |
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 1/48 | 7.397492 | 7.402554 | 0.00506168 | 0.02589501 |

Only the opening, chart and stock identifications come from shot zero. These are predictions on commissioned copies. Use the [pair calibration](../../README.md#a-second-instrument-using-only-stock-arrivals) with stationary random phase on the c5 blank, matched longitudinal reference and centred other modes. Keep c2 parked between split and reset. Retain the terminal order only after recombination. The cooperating partners can compare $X,Y$ quadrature squares on separate copies and sort the final readings by that order. The exterior owners compare the next c3 record on their own c6 clocks. Work here is the net change in the conserved field quadratic $Q/(2\kappa)$, with the common ground subtracted. Multiply by $h=1/3$ for an account in $hQ/(2\kappa)$.

## Include the split and the return

Write $u=(1,-1)$, $v=(1,1)$, $a=3Cu$, $b=3Cv$, where $C$ is oriented seam by face incidence. Let $L=\|a\|^2/(2\kappa)$ and $W=\|b\|^2/(2\kappa)$. The first pair gives $(7/2,5/2)$, the second $(3,3)$. The odd mode has $C^TCu=\lambda A u$, $A_f=K_f/6$ for $K_f$ corners, $N=u^TAu=2$ and $\lambda=7,6$ respectively. In the [declared quantization](../../../../../SPEC.md#declared-construction),

$$
 X=(Cu)^TE,\quad Y=u^TAB,\quad D=\kappa\lambda N,\quad
 [X,Y]=iD,\quad P=X-\lambda Y/6,\quad
 \widehat H=\frac{P^2+\Omega^2Y^2}{2D}-\frac{\Omega}{2}=\Omega n,
 \qquad \Omega^2=\lambda(1-\lambda/36).
$$

Use $S$ for the dressed direct swap and $R$ for the odd loop. Since $SRS=R^{-1}$, the split and inverse combine to $(I+iSR^2)(I-iS)/2$. On the home order $R$ writes $a$. An arrived stock undergoes the direct return. Its link shift cancels the direct part of either arrived path, including in the presence of the commuting helper writes. Thus the odd amplitudes after reset are

$$
 K_+=\tfrac12(I+D_{-2a})=e^{i\alpha}\cos\alpha,\qquad
 K_-=\tfrac i2(D_{2a}-I)=e^{-i\alpha}\sin\alpha,\qquad
 D_a=e^{-i\alpha},\quad\alpha=3Y/\kappa .
$$

Here $+$ is home and $-$ arrived. The helper operations leave zero common displacement at home and one fair sign of $b$ on arrival. The [stock replay](../read.py) verifies both orientations and terminal orders. The common displacement has no odd projection. Its cost on arrival is $W$ since the remaining modes start centred and independent. Assigning a price to each path before interference would change the experiment.

For $f_+=\cos\alpha$, $f_-=\sin\alpha$ and $A_0=3\lambda N$, use $L=A_0^2/(2D)$ and braces for the anticommutator. The exact identity is

$$
 K_s^\dagger\widehat H K_s
 =\tfrac12\{f_s^2,\widehat H\}
   + L - \frac{s A_0}{2D}\{P,f_s^2\}.
$$

Indeed $f\widehat H f=\{f^2,\widehat H\}/2+D(\partial_Y f)^2/2$. The derivative term and $L f_s^2$ sum to $L$ in each order. The last anticommutator averages to zero on each oscillator number level. It is proportional to the commutator of $\widehat H$ with a primitive of $f_s^2$ in $Y$. The stationary mixture is diagonal in these levels.

## Condition on the order before comparing work

Let $V=e^{-2L/\Omega}$, $z=4\sqrt{LH}/\Omega$, $T(H)=VJ_0(z)$ and $p_s=(1+sT)/2$ as in the arrival test. The incoming number weights are Poisson with mean $H/\Omega$ by uniform phase averaging of a coherent displacement. Weighting them by the probability of the later order gives conditional incoming mean

$$
 I_s=H+\frac{s\Omega H T'(H)}{2p_s},\qquad
 \Omega H T'(H)=-\Omega V zJ_1(z)/2.
$$

This follows by differentiating the Poisson weights in $p_s$. It specifies the joint law if the incoming energy level is copied without disturbing the diagonal input. Such an instrument is an additional hypothesis. The unconditional work needs no input level reading. The odd energy at exit conditioned on order $s$ is $I_s+L/p_s$. Hence the field gains are

$$
 G_s=L/p_s+\mathbf1_{s=-}W,\qquad
 \overline G=2L+p_- W,\qquad
 \overline G(H)-\overline G(0)=W[V-T(H)]/2 .
$$

| Occupied pair | Home probability | Home gain | Arrived gain | Mean confined energy after reset |
|---|---:|---:|---:|---:|
| 38077–38078 | 0.525077 | 6.665689 | 9.869615 | 7 + 1/56 |
| 77348–77458 | 0.532482 | 5.633993 | 9.416866 | 6 + 1/48 |

Without the helper both orders emit and the mean gain is $2L+W$. Without the common word it is $2L$. Both controls erase the work contrast. A phase-locked opening with $X=x,Y=0$ changes the odd mean gain to $2L-3xV/\kappa$. Reversing $x$ reverses this correction. This control tests the stationarity assumption.

## Which work stays nearby?

All odd energy stays on the pair under any number of free steps of the same chart, by the eigenmode certificate. At reset the common pulse is also supported on the pair. After one step a disjoint seam $j$ with one-pulse electric response $\beta_j$ has $E'_j=\beta_j=(CB')_j/3$ in the pulse difference. Its electric square in the completed quadratic is $(E'_j-(CB')_j/6)^2/(2\kappa)=\beta_j^2/(8\kappa)$. The fair sign cancels linear cross terms. Summing over the fully indexed disjoint seams in the [outside receipt](../readings.json) gives $1343/109512$ and $349/29241$ per pulse. The occupied excesses are $0.0000141023$ and $0.0000201375$. This measures one positive part of the field work.

Even exact total work and positivity allow different local accounts. For each seam between faces $l,r$ allocate the following contribution to $Q$, with symmetrized products for operators,

$$
 E_j^2-E_j(B_l-B_r)/3+t(B_l^2+B_r^2).
$$

Leave $(K_f/6-d_f t)B_f^2$ at face $f$, with $d_f$ its number of nonzero boundary incidences. These terms sum to $Q$. Each seam term is nonnegative by completing the electric square and using $(B_l-B_r)^2\le2(B_l^2+B_r^2)$ for $1/18\le t\le1/6$. The residual is nonnegative since $d_f\le K_f$. The [two-ring extraction](../../../../../particles/observer_census/free_field/rest_term/extract.py) includes all incidences of faces carrying a magnetic difference at the first step.

Count both pair faces and every seam with both owners on their support as internal. In either allocation all odd energy is internal. For the common pulse the internal portions after one step differ.

| Faces | Pulse $W$ | Internal at $t=1/6$ | Internal at $t=1/12$ |
|---|---:|---:|---:|
| 38077–38078 | 5/2 | 10661/4563 | 42421/18252 |
| 77348–77458 | 3 | 27412/9747 | 54145/19494 |

The local occupied excess is $H$ plus the internal portion times $[V-T(H)]/2$. Averaging the independent pulse sign removes odd–common cross terms even on this restricted sum. The [receipt](readings.json) also gives boundary, disjoint and remaining face terms. These are accounting choices with identical readings. A unique mechanical stress assigned to a region needs another calibration.

## Test a closed power supply

Suppose field energy adds to all remaining energy with interactions off at the endpoints. Exact conservation then forces mean depletion $\overline G$ in the remaining accounts, and an additional debit $W[V-T(H)]/2$ on occupied copies. The positive blank gain already rules out return of every other mean energy. Restoring material labels only proves cancellation of the corresponding net writes. No meter in this protocol prices the drives, stored terminal bit, memory erasure or other internal losses separately. The balance yields their necessary aggregate debit under conservation. It leaves total mechanical stress undetermined.

There is a stronger check for the exact c5 gate. Start on the odd ground. The doubled displacement has a coherent number law of mean $\mu=4L/\Omega$. For each $n>0$ the undisplaced path has zero overlap with level $n$, so

$$
 \Pr(s,n)=e^{-\mu}\mu^n/(4n!)
$$

in each order. Summed over both, the probability of more than eight odd quanta is 0.071088 and 0.047332 respectively. For every finite cutoff the tail is positive. A conserving implementation whose blank has strictly bounded available total energy above lower bounds for all other stores cannot reproduce this exact channel. This uses spectral energy conservation with decoupled endpoints. A bound on the mean alone does not suffice. Finite-resolution approximations and other preparations remain open. No odd number counter was run.

## Replay

Release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.ledger
python3 -B -W error -m "$p.balance" --archive
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~

Omit `--archive` to use the committed sample. The mounted check reads the bounded [stock sample](../STOCK.md#replay) and verifies the manifest. The tests apply the two splitters and opposite displacements directly in 56 and 80 oscillator levels. Those truncations check the numerical balances. The identities above use the untruncated c5 oscillator.
