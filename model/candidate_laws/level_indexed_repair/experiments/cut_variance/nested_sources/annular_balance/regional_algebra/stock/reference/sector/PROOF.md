# Which probabilities does this shell forecast need?

On opening 1525 fix donor 3 and exactly one optional grant. Denote the full probabilities of funding 9, 4 and 6 by $m,x,y$, respectively. The original cut-3 journal for 9 is a singleton. The other two have the same cut-3 journal and distinct completions. None of the thirteen other settings shares either journal. Cuts 4 and 5 distinguish all three individually. These are statements about the actual journal partition across all sixteen settings. Keep the measured journal partition fixed. The other thirteen settings may carry arbitrary weights that stay fixed under the transfer. [Original source books](../../parity/fresh/README.md)

Move full probability $t$ from 9 to 4. On the domain where both probabilities remain positive, differentiating $-p\ln p$ gives the following slopes at $t=0$.

| Reading | Transfer 9 to 4 | Transfer 9 to 6 |
|---|---:|---:|
| Cut-3 interior entropy | $\ln[m/(x+y)]$ | $\ln[m/(x+y)]$ |
| Cut-3 mean log number of distinct completions, $K$ | $+\ln2$ | $+\ln2$ |
| Cut-4 and cut-5 interior entropy | $\ln(m/x)$ | $\ln(m/y)$ |

At $m=x=y=u>0$, the two positive openness responses each balance an interior entropy slope of $-\ln2$. Both outer slopes vanish. Shifting weight from 4 to 6 leaves the cut-3 entropy and openness exactly constant along the whole transfer. The resolved outer entropies have zero **first** derivative at equal weights. A resolved entropy can change at second order. These rates use one unit of **full** probability. For fixed sector weight $P=m+x+y$, moving a fraction $\tau$ of the conditional sector distribution moves $t=P\tau$ of the full distribution. Full entropy changes per unit $\tau$ at $P$ times the tabulated rate. Conditional sector entropy changes per unit $\tau$ at the tabulated rate.

At fixed $P$, write $D=x+y$ and $u=P/3$. Up to unchanged terms the cut-3 counted stock $S+K$ is $-m\ln m-D\ln D+D\ln2$. Its deficit from the restricted ceiling is

$$m\ln(m/u)+D\ln[D/(2u)]\ge0.$$

Equality holds exactly at $m=u,D=2u$, including all internal splits of $D$. The ceiling concerns the pooled cut-3 journal and the **log count** of its distinct completions. If those completions have unequal exposure, their conditional Shannon entropy is smaller than their log count. Relative weights or stationarity of the other thirteen preparations are unnecessary for the restricted maximum. Identifying that ceiling as physical area at fixed proper volume still needs the physical bridge on these very variations. [Checked finite argument](Sector.lean)

**Imperfect dose calibration.** If the measured odds $r=m/D$ lie in $[l,h]$ with $l>0$, then the cut-3 slope lies in $[\ln l,\ln h]$. It remains negative whenever $h<1$. If $1/\kappa\leq2r\leq\kappa$, its error from $-\ln2$ is at most $\ln\kappa$. Two calibration-free consistency checks survive even when $m,x,y$ differ. The excess of the resolved-cut slope above the coarse slope is $g_x=\ln(D/x)>0$ or $g_y=\ln(D/y)>0$ for the two respective transfers. Hence $e^{-g_x}+e^{-g_y}=1$. If $x=y$, both gaps equal $\ln2$ for arbitrary positive $m$. On observer 12’s [64th-credit control](readings.json.gz), $m:x:y=22:21:21$. The measured-odds derivatives are $\ln(22/42)$ and $\ln(22/21)$, which still differ by exactly $\ln2$.

For a stationary spherical reconstruction with a common radius, independent physical volume control, the physical entropy identification and positive conversion, the equal-dose result gives the same positive inner motion-and-lensing response to either transfer, and zero outer first-order response. The within-doubleton control gives zero in both bands. Area calibration and the observer motion and shear comparisons are separate premises. [Shell implication](../../../../shell_survey/WINDOWS.md)

When one physical entropy-to-area conversion holds across the three radii, a weighted difference of the independently surveyed bands cancels the absolute outer slope. Its sign follows from $g_x>0$ or $g_y>0$ for any positive arm probabilities, even with an uncalibrated singleton exposure. [Two-band observable and calibration](SHELLS.md) · [Registered radar control](RANGES.md)
