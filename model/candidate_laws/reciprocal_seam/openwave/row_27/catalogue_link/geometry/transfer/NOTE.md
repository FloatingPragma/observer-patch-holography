# A changed clock phase and an unchanged return on the same source

**The two end stations record opposite phase changes. Reversing the pilot shows that neither change travels with it.** Three contacts on the [stationary A/B source](../../../../row_26/catalogue_source/transfer/NOTE.md) recover both oscillation rates from just the first two comparisons after launch and a local calibration. They predict the signed reading on the entire reverse path through seven counts, including its change of sign at count four. The rates independently reproduce the clock conversion used to weigh the source.

[Replay](read.py) · [Probability banks](readings.json) · [Gate and filter tests](test_phase.py) · [Finite identities](Phase.lean)

## Launch a mark on each arm

Use the 13 owners and 15 contacts of the [three-face charge comparison](../../../../row_02/enclosure/transport/transfer/reciprocal/README.md), footprint **79044661257994**, block **1486**, release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1553752000 to short addresses. The archive supplies the lead. These predictions use the restricted three-face instrument, controlled gradients, common c5 blank and all alternatives of the new stationary quadratic comparison. The pulse signs, ages and charge placements are hidden from the decoder. Only the pilot sign and the chosen appointments are shared. The larger enrolled chart is a different instrument.

| Face | Ordered rim after 664 | Terminal direction |
|---|---|---|
| 0 | 996, 1016, 968, 644, 688 | 968 → 644 |
| 1 | 667, 665, 998, 999, 996 | 665 → 998 |
| 2 | 688, 691, 689, 666, 667 | 689 → 666 |

Launch on 0 or 2. With propagation parked the local sender picks two rim stocks whose charges differ by one. Exchange the two along one arc, undoing the approach after its last swap. Exchange them back along the other arc the same way. Ten dressed exchanges restore every tag and write the signed face column $\pm C_i$. Reverse the word for the opposite sign. The replay finds the pair on both launchers in **all 73 preparations**, treating equal-charge spectators identically and checking every tag. The pilot is a supplied test signal. Its mean added quadratic cost is $6/36$ on either arm by vanishing mean circulation.

The participants match continuing local c6 counts by c3. After launch allow only the free c2 rule until the chosen count from zero to seven. Each receiver then reads its own directed seam on separate copies. Park the field and bring the guaranteed upper from 968 and colour from 998 to the first and second end, respectively, along the [listed paths](read.py). No approach uses the measured seam. Its reading is unchanged. These are terminal detector operations, with no feedback to the flight.

## One more local interval gives two distinct readings

Use the [exchange marker](../../../../row_28/record_ball/recovery/ports/marker/README.md) with its supplied phase analyser. Split the two orders coherently, advance once, recombine and count both exits. A swap writes $+1$ on the stated seam. For its incoming electric reading $E$ the relative electric phase is $-\gamma(2E+1)$, $\gamma=1/108$. The magnetic factor commutes with the write. On four copies or banks use analyser angles $0,\pi/2,\pi,3\pi/2$. With exchanged fractions $p_a=(1-\mathrm{Re}(e^{ia}Z))/2$ the two components give
$$
 Z=p_\pi-p_0+i(p_{\pi/2}-p_{3\pi/2})
   =e^{-i\gamma}\langle e^{-2i\gamma E}\rangle.
$$
This uses the characteristic function of the whole incoming distribution. For either preparation $P$, let $H_{ij}(n)$ be the electric displacement at receiver $j$ due to one positive launch at $i$. Linearity of free transport gives an exact translation of the entire law, including any common noise. Hence
$$
 Z^\pm_{P,ij}(n)=Z^0_{P,j}(n)e^{\mp 2i\gamma H_{ij}(n)}.
$$
At zero the sending face reads a unit displacement. Thus $-\arg(Z^+/Z^-)/4$ there measures the one-interval action gain. The four estimates at 0 and 2 on A and B are within $5\times10^{-11}$ of $1/108$. This checks a local phase response in the stated action convention.

* The mean phase $\arg(Z^+Z^-)/2$ at count one changes by **−37.84, +139.30, +171.53 nanoradians** at 0, 1, 2 respectively, A minus B for a launch at 0. This is a source-sensitive clock reading despite the matched individual electric means and squares.
* The difference $-27\arg(Z^+/Z^-)$ measures $H_{ij}(n)$ on the calibrated branch. It is **identical** on A and B in the unrounded model, for every free wait. Even with one sign held fixed the raw A-to-B phase difference is all in $Z^0$. No station has to know the hidden charge placements to remove it.

For the background calculation each private outer edge has c5 electric variance $3/\sqrt{4(1-4/36)}+6/\sqrt{7(1-7/36)}$ by projection onto the two mode sectors. Multiply its Gaussian characteristic function by the weighted phases of the exact gradients and signed displacements. The equal-sign mixture gives cosines on the pulse branches. Its full distribution need not be stationary. The [tests](test_phase.py) independently integrate the two interfering amplitudes and both exits at count zero.

## Remove the endpoint filters and predict the unused direction

Take $H_{ij}$ as a formal series in one paired delay $z$, sender first. A separate scalar linear filter at the launch and pickup multiplies the path by $S_i(z)D_j(z)$. The four-path ratio
$$
 R=\frac{H_{02}H_{21}}{H_{01}H_{22}}
$$
cancels these filters, including separate delays, even if they change between preparations. Align each series at its first nonzero coefficient, retaining the net onset of the ratio. This covers filtering of the decoded linear records. It excludes nonlinear material encounters or changes of the spatial launch pattern. Under this hypothesis, fewer than four paths on separate source and receiver labels fit arbitrary compatible gains on a tree.

Here the three private terminals each see one face column with coefficient one. Allow unknown parameters $k,l$ on the common and zero-sum face directions. Free propagation in either mode $x$ has first two taps $1,1-x/9$ and recurrence coefficient $2-x/9$, hence
$$
 P_x(z)=\frac{1-z}{(1-z)^2+xz/9}.
$$
The diagonal response is $d=(P_k+2P_l)/3$, the off-diagonal $e=(P_k-P_l)/3$. After endpoint cancellation,
$$
 R=e/d=\frac{g z}{1-r z+z^2},\qquad
 g=(l-k)/27,\quad r=2-(l+2k)/27.
$$
Read $g$ from the leading coefficient and $r$ from the next coefficient divided by the first. The signs matter. The receiver recovers $k=9(2-r-g)$ and $l=9(2-r+2g)$. Equal modes give no remote signal and no inverse. On the measured comparison $g=1/9,r=13/9$. Both arms return **4 and 7** within $7\times10^{-7}$ from the rounded probabilities. Their angular advances are $\arccos(1-x/18)$ per paired interval. On the unit circle $R=1/(18\cos\omega-13)$, so the regular relative phase has zero frequency derivative away from singularities and zeros of the measured paths.

Without using **any** $2\to0$ outcome, predict it by
$$
 (1-r z+z^2)H_{20}H_{01}=g z H_{00}H_{21}.
$$
The nonzero first remote tap of $H_{01}$ allows recursion. The predicted third, fourth and seventh readings are about $+0.115226,-0.141899,-0.180478$. Across all fourteen held values the rounded calculation misses by less than $10^{-6}$. These are internal checks of a known model. The exact tests also recover changed rates with unknown filters, distinguish exchanging the two rates, and detect an extra $1/1000$ on just the third reverse reading.

Finally use the independent quadratic prices $4/45,29/360$ in the [source experiment](../../../../row_26/catalogue_source/transfer/NOTE.md). Weight each by $\theta_x/\sin\theta_x$ using the recovered angles. The inferred energy difference is **0.00317047238** from the A clock bank and **0.00317047244** from B against 0.00317047254 in the source calculation. The prices and the additive generator convention are inputs. The transfer experiment checks the two rates without fitting the energy.

### A clock change that this comparison can detect

Hold the mode shapes, launch and analyser fixed. As a sensitivity control, let the free rotation during each recorded interval be $\alpha\theta_x$ for both modes, with the original electric kick at the same phase. One measured ratio is enough to challenge this control. The ordinary response at count $n$ is $\cos((n+1/2)\theta_x)/\cos(\theta_x/2)$ by the recurrence. Rescale the **elapsed** part only. The first coefficient of $R$ becomes
$$
 g(\alpha)=\frac{p_4(\alpha)-p_7(\alpha)}3,\qquad
 p_x(\alpha)=\frac{\cos((\alpha+1/2)\theta_x)}{\cos(\theta_x/2)}.
$$
On $0.9\le\alpha\le1.1$ the [interval test](test_phase.py) gives $g'(\alpha)>0.1$. Adding $1/1024$ to $\alpha$ raises $g$ by 0.00012468 to 0.00012469. In contrast the two printed banks give 0.11111111283101 and 0.11111111275401. Even granting another $10^{-8}$ per decoded tap beyond the rounding allowance below, a candidate matching either bank has $|g-1/9|<8\times10^{-8}$ and therefore $|\alpha-1|<8\times10^{-7}$ on this branch. This is the precision of a simulation control, conditional on the stated mechanism and tap precision. Rescaling the physical time unit and both oscillation rates inversely leaves the readings invariant.

## Sensitivity and scope

The printed probabilities are simulations rounded to $10^{-10}$. With visibility above 0.99 and absolute error $p$ per probability, each phase costs at most $\arcsin(2\sqrt2 p/0.99)$ on the unwrapped branch. At rounding precision $p=5\times10^{-11}$ the A-minus-B mean phase costs less than 0.29 nanoradian and the signed displacement less than $\epsilon=10^{-8}$. At the unfiltered calibration the first remote taps are $1/9$, the next $16/81$, and the diagonal starts at $1,1/3$. The [rational bounds](test_phase.py) propagate this error to $4\epsilon$ on $g$ and $77\epsilon$ on $r$, hence $765\epsilon$ on each mode parameter. The numerical forecasts use the actual rounded banks. No shot count or experimental precision is claimed. [Lean](Phase.lean) checks the scalar and convolution identities and final error propagation.

A detectable source phase, reciprocal timing and a signed contact response are all available on the same preparation. The source phase is a detector intercept. The comparison supplies neither calibrated proper clock-rate differences nor an angle on a spatial sky. A change common to separable endpoint filters would be invisible to the ratio, and changed propagation outside the clamped aperture is untested. The [regional implication](../six/NOTE.md) still needs a matched physical stress, proper region and correspondence to the clocks and signals.

From RER use the adjacent Collider or omit its switch for the saved sample.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer
d=$(printf %s "$m" | tr . /)
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Phase.lean")
~~~
