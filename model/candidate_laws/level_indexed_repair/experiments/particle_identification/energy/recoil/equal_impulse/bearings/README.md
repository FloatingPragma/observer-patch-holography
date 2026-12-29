# A measured change of bearing at two recoil forks

**The target released at 2027 took different outgoing bearings with and without a driver.** An independent survey of the same stations resolves the difference at both forks. It also resolves a turn from the target’s incoming direction on each driven shot.

| Fork | Target arrives from | Leaves alone towards | Leaves with driver towards |
|---|---:|---:|---:|
| 1896 | 1833 | 1873 | 1903 |
| 1960 | 1873 | 2025 | 1967 |

Each route is the unique funding history compatible with the two-ended science books. The approach from 2027 up to and including the fork is identical for that driver and the solo control. [Original complete Level 202 shots](../README.md)

### 2a, 2b · The independent ruler

On copies after the original flight settled, open the fork and its three neighbours for service. The surrounding stations collect every outward payment and remain closed to issue. Fund each of the four stations separately with 18 grants. Test a zero-grant blank. Repeat with one extra station open beyond the driven exit, using 141 grants per source. All 32 funded trials restore every interior stock and ready door. Every issue has a matching receipt. The eight blanks are silent.

For donor $j$, divide station $i$’s excess issues by three times the dose to obtain $H_{ij}$. On the four enrolled landmarks $H$ is symmetric. Their squared survey separation is $D_{ij}=H_{ii}+H_{jj}-2H_{ij}$. Polarizing these six readings yields the Gram matrix of the three outward legs. Its diagonal entries are $5/9$ and its off-diagonal entries $2/9$ on the four-station aperture. The outgoing cosine is therefore $2/5$. Extending the aperture changes it to $10/\sqrt{711}$. Each aperture returns the same matrix on both the solo and hit copies. [Plan](PLAN.md) · [Native acquisition](acquire.py) · [Paid notebooks](books.json.gz) · [Exact reconstruction and five-station matrix](read.py)

### What changes without choosing a tick

For positive magnitudes $a,b$ along bearings with cosine $c$, the vector change divided by $(a+b)/2$ is at least $\sqrt{2(1-c)}$. Squaring follows from $a^2+b^2-2cab=(1-c)(a+b)^2/2+(1+c)(a-b)^2/2$. For hit versus solo outgoing motion this lower bound is **1.09545** or **1.11801**, respectively (rounded). On a driven shot the incoming travel points *towards* the fork, reversing the sign of the cosine. The corresponding lower bounds are **1.67332** or **1.65833**. The change transverse to the solo exit is exactly $\sqrt{21}/5$ or $\sqrt{611/711}$ of the driven outgoing magnitude, independent of the solo magnitude.

Every passive reciprocal extension preserving the measured three unit bonds at each landmark still gives an outgoing change of at least $\sqrt{2/3}$ times the mean magnitude. Every through-flight on this ruler also turns by at least 90° between distinct neighbours, including the solo flight. The split between the two outgoing bearings isolates what changed when the driver was added. [Proof for all such apertures](APERTURE.md)

These are geometric constraints. Applying them to physical segment velocities requires spatial chord bearings in one shared observer frame. Applying them to momentum additionally requires alignment of mechanical momentum with those bearings. Both bounds hold for arbitrary positive magnitudes. Separating driver impulse from guide reaction requires a further mechanical comparison. [Support response on these shots](../support/README.md)

The target and driver together also set a lower bound on the impulse exchanged with the guide if momentum follows these bearings. [Two-passage momentum balance](IMPULSE.md)
