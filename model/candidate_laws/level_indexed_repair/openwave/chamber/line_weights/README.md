# How much signal falls at hydrogen’s predicted frequencies?

Ada uses **one red line** to set the frequency scale. Three other bands then contain **4.413–4.790%, 1.317–1.694% and 0.507–0.884%** of the normalized optical response. Every positive spectrum that can reproduce the signed readings to one detector count must put at least the quoted minimum in each window. Light leaking in from outside the windows cannot account for these readings. Bea obtains the same bounds from her own book. [Original records](../concrete-spectrum.json) · [Mounted optics](../../MEASUREMENTS.md#ow-31--which-bands-and-nodes-were-predicted) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=hydrogen-band-weights)

## What the observers could predict

Ada’s first 16,384 contacts put red at bin 853 in the previously calibrated red interval. For each proposed level $n$, set the centre in cycles per contact to $(853/16384)|1/4-1/n^2|/(1/4-1/9)$. Each window has half-width $24/65536$. Only red sets the scale. The hydrogen dipole model for a prepared $2p,m=0$ state also predicts the normalized contributions below without an intensity fit. They refer to a dipole autocorrelation. Photon counts in a decay require a different measurement. [Reference wavefunctions](https://www.physics.mcgill.ca/~hilke/558/558_atoms.html) · [Exact dipole calculation](hydrogen.py)

| Proposed level | Centre, cycles/contact | Weight allowed by the source-present book | Hydrogen component | Already-full control, upper bound |
|---|---:|---:|---:|---:|
| 3 · red calibration | 0.0520630 | 34.831–35.209% | 35.0284% | 0.189% |
| 4 | 0.0702850 | 4.413–4.790% | 4.6011% | 0.189% |
| 5 | 0.0787192 | 1.317–1.694% | 1.5049% | 0.189% |
| 6 | 0.0833008 | 0.507–0.884% | 0.6952% | 0.189% |

The intervals round outward. Their source is the first 65,536 contacts. Complete Level 4 and bounded Level 202 reproduce the same mounted preparation. This is a retrospective comparison on published books. The three higher bands were withheld from the scale calibration.

**A check that can fail on later receipts.** Choose a delay using the early book alone. Positivity bounds how much the signal can change when the same delay separates a previously seen sample and a later sample. The source-present book passes all 32,808 comparisons. Erasing the later samples violates 14,348 bounds. The earlier record also bounds a twice-as-long frequency filter, but that filter still passes with an erased suffix. A separate test on each individual band predicts a positive signed response using only the early segment. All four later readings pass, and erasing or swapping the entire late segment breaks every band forecast. [Controls and positive-spectrum certificates](CERTIFICATE.md)

## Which angular channels contribute?

Assume a normalized Coulomb $2p$ radial input and a dipole sending an unknown fraction $p$ of its squared norm into the s channel and the rest into d. For each level write $s_n,d_n$ for the squared radial dipole integrals divided by $\langle r^2\rangle=30$ in Bohr units. Its contribution is $p s_n+(1-p)d_n$. Any other transitions folded into the same band add nonnegative weight. This test assumes the named components lie in the respective windows and the readings share that total dipole normalization.

* **Red limits the d contribution.** The pure-s and pure-d radial predictions are 2.9353% and 75.1448%. Red’s upper bound of 35.209% therefore requires $p>0.5530$.
* **The near-zero band limits the s contribution.** A pure s channel puts 90% of its weight in the degenerate $2s$ contribution. There is no $2d$ state. The observed near-zero band has at most 50.185%, requiring $p<0.5577$. The ground-state window at 27/5 times the red reading gives a separate upper bound of 0.5912.
* The permitted s fraction is **55.30–55.77%**. The polar dipole on $2p,m=0$ predicts $5/9$, or 55.56%. Both pure-channel models fail. The bound allows unresolved contributions within the common normalization. A separate background that changes that normalization, a shifted $2s$ component outside the window or different radial matrix elements would require a new comparison.

The real autocorrelation folds either energy-gap sign and integer sampling aliases together. Four disjoint bands require at least four distinct absolute folded gaps in a finite, unitary, discrete-mode interpretation. A continuous spectrum can also put weight in those windows. For example, broaden each line uniformly by half-width $1/(1024\cdot131072)$ cycles per contact. At every observed index the ideal reading changes by at most $(2\pi/1024)^2/6$, less than 0.206 detector count. Adding this to the verified witness error below 0.686 gives a continuous spectrum within 0.90 count of every reading. The finite chamber supplies discreteness. The mount supplies the binding interaction, dipole readout and normalized positive response. OW-31 still needs an interaction between freely evolving repair excitations that predicts their transitions and spatial nodes.

## How the finite bounds work

For a normalized positive measure $\mu$ on the frequency circle take its even part. Each signed word divided by 32767 estimates $C_t=\int\cos(2\pi tf)\,d\mu(f)$ within $1/32767$. Explicit finite positive weights satisfy that tolerance on every signed word. Ada counts three credits per sample interval. Bea matches the same contacts with intervals of six or nine of her own credits. [Signed pages](../signed-pages.json) · [Protocol](PLAN.md) · [Existence check](CERTIFICATE.md)

For a record of length $L=2K$, use $D_K(x)=K^{-1}\sum_{j=0}^{K-1}e^{2\pi ijx}$. At grid point $m/L$ take the nonnegative response $|D_K(f-m/L)|^4$, normalized across all $L$ points. The sum before normalization is constant and exceeds one. The trigonometric polynomial has degree $2K-2<L$, and its constant coefficient times $L$ is $L(2K^3+K)/(3K^4)$. Each receiver obtains a bank total directly from its cosine words. At circular distance $d$ in grid bins the normalized response is at most $1/d^4$, by $|\sin(\pi x)|\ge2|x|$ for $|x|\le1/2$. Summing both tails beyond $g$ bins gives at most $e(g)=2(g^{-4}+1/(3g^3))$.

Use banks at both signs of the centre, counting an overlapping bin once. With $g=8$, the inner bank of half-width 16 bins minus $e(g)$ bounds the true 24-bin window weight from below. The outer 32-bin bank plus $e(g)$ bounds it from above. For the longer filter use half-widths 8 and 40 on the early grid, allowing both $e(8)$ and $e(16)$. Intersect each readout interval with its physical range $[0,1]$. On the already-full control the untruncated intervals include zero in all four optical bands.

The [reader](read.py) uses integer window coefficients, a cosine table enclosed by repeated square roots and a per-word error propagated through the signed filter. The band bounds require no choice of outer radial potential or line inventory. Run `python3 -IB read.py` here with NumPy. Run `python3 -IBS hydrogen.py` for the reference weights alone.

A driven preparation now selects the outgoing bands before spatial detection. Starting from one radial bin reproduces the two radial patterns and gives an independently calibrated excitation energy for each normalized output. [Pulse, apertures and energy readings](pulsed/README.md)
