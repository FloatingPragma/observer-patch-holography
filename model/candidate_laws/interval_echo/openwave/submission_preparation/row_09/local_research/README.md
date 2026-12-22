# Full-band light receiver

**Official M10 mark 🚧.** The published Row 9 test is “light charge-0 states released in decays.” This local study tests a new receiver for that criterion on the guarded short source. The original full-window clock retained four positive diagonal Fourier bins, and the closest excluded line at 45 dimers entered its highest admitted bin strongly enough to leave attribution unresolved. The new receiver keeps the entire positive window and uses independent pulse and parent comparisons to set its resolution. The bound source dependencies are the confirmation files on RER base `d1108910a827557d95858d0decd79e579af49b34` and the recorded candidate overlays. [Published row](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/MODELS.md) · [Original full-window comparison](../clock_resolution/README.md) · [Local design and falsifiers](DESIGN.md) · [Source bindings](../confirmation/bindings.json)

## What the observers compare

The source observer records parent preparation and the later isolated exchange word, including both signs and omission. The aperture observers retain the independent material read of the receiving region and its signed complement. The external source records both quadratures at both calibrated dwells against true negative, neutral, and positive load standards. A scalar conditional fringe on the actual charge branch makes the stored probe law conditional only on the measured aperture charge on that event. The terminal observer reads four timing registers and the compiled whole-guide vacuum analyzer. The complete bank joins the parent and optional far exchange, the signed charge, the clock plus vacuum exits, and the external probe output. All nonselected clock histories form the outside exit. The no-parent records test whether the parent read matters to the attribution.

Both local pulse angles come from the signed two-outcome records on independently prepared native rails. Their finite recurrence determines the phase enclosure for the declared guide. The separately clocked parent gives the energy threshold. The code audits classification against the **ordinary integrated contact energy** for every one-mode reference. It checks that comparison against every one-mode energy in an explicit three-dimer addressed model at both full and half duty. Each charge sign has an independently prepared line and positive receiver standard on the same timing hardware. The synthetic event count banks are labeled draws from the finite computed joint law. Their intervals quantify the sampler and the fixed-grid numerical difference. [Calibration and timing code](clock.py) · [Composition and controls](run.py)

## Why the bound covers every Fourier origin

For register size $M$ and common grid shift $\tau\in[0,1)$, a diagonal label $j$ reads $\theta_j=2\pi(j+\tau)/M$. Because the four time registers are independent, the corresponding coefficient at phase $\phi$ is

$$
D_M(\theta_j-\phi)=\left[\frac{1}{M}\sum_{t=0}^{M-1}e^{it(\theta_j-\phi)}\right]^4.
$$

The read retains every $0<\theta_j<a$ for the calibrated lower cutoff $a$. The nearest excluded true phase stays at least $\gamma$ above $a$ throughout its enclosure. If the clock spacing is $\Delta=2\pi/M$, the distances of retained bins from each excluded phase are bounded below by $\gamma,\gamma+\Delta,\ldots$. On the unaliased domain the modulus of $D_M$ is bounded above by $(\pi/(M d))^4$ at distance $d$. The squared Frobenius bound for excluded modes is therefore at most

$$
\sum_{j\ge0}\left(\frac{\pi}{M(\gamma+j\Delta)}\right)^8
\le\left(\frac{\pi}{M\gamma}\right)^8\left(1+\frac{\gamma}{7\Delta}\right).
$$

The bound uses the unit total terminal-mode coupling and an integral for the decreasing tail. An admitted phase at least half a bin inside the window has a retained nearest bin at every origin. Its amplitude there is at least $(2/\pi)^4$ times the independently calibrated terminal coupling. For several admitted lines, the code subtracts the Frobenius upper bound on off-diagonal couplings at their separated nearest bins. The fixed certificate chooses the first dyadic $M$ with a bright clearance of eight bins and the needed light margins. The proof uses the actual phase separation, with no preference for the label of an emitted product.

The vacuum tag leaves only the one-excitation contribution of the terminal phase on this charge branch. The pre-opening modal word with one admitted occupation and all other vacuum entries is the record of the compiled exchange analyzer, used to audit the strength of that source contribution. The preparation, opening, analyzer and partial flight allowances enter in amplitude. Four controlled temporal histories each use at most $M-1$ whole native periods and an inverse, so the extrapolation pays up to $8(M-1)$ times the stated single-cycle error. The finite result assumes the retained coherent timing controller with its specified error. A full compiler for the enlarged timing-register Fourier rotations lies outside this component study. [Exact delay-path and origin checks](audit.py)

The joined light contribution concerns the recorded lower-parent branch on this finite guide. A bath-only spectral read before the parent measurement and a detached-product measurement have their own hypotheses and apparatus.

## Results

Every accepted layout gives one positive ordinary line below the parent cutoff. The required resolution is 4096 labels on 21 and 23 dimers and 131072 on 45. On 45 dimers the first excluded phase is 0.0129078591, with a certified gap of 0.000407868 above the cut. The 47-dimer layout is refused because the inherited route supplies only 91 of the required 94 rails. The matched half-duty control has positive neighbor handoff of 0.061972, both signed standards live, and all its ordinary one-mode energies above the cutoff. The direct full-addressed derivative and the reduced rotation give maximum ordinary-energy integral discrepancy $6.98\times10^{-14}$ across the small native tests.

The table gives the lower hot-minus-control excess per deterministic hot start. The computed column takes the minimum across both mouths and the zero and half-bin origins. The all-origin column takes the smaller of the two mouth bounds and covers every common Fourier origin at the selected resolution.

| Dimers | Hold | Bath | Computed excess | All-origin excess |
| ---: | ---: | --- | ---: | ---: |
| 21 | $4n$ | Inherited | $1.50849\times10^{-4}$ | $5.33501\times10^{-5}$ |
| 21 | $8n$ | Inherited | $1.56002\times10^{-4}$ | $5.51753\times10^{-5}$ |
| 21 | $4n$ | Isolated product | $8.20750\times10^{-6}$ | $2.87641\times10^{-6}$ |
| 21 | $8n$ | Isolated product | $9.14382\times10^{-6}$ | $3.20571\times10^{-6}$ |
| 23 | $4n$ | Inherited | $1.35452\times10^{-4}$ | $4.54194\times10^{-5}$ |
| 23 | $8n$ | Inherited | $1.41009\times10^{-4}$ | $4.72883\times10^{-5}$ |
| 23 | $4n$ | Isolated product | $5.64222\times10^{-6}$ | $1.85149\times10^{-6}$ |
| 23 | $8n$ | Isolated product | $6.11691\times10^{-6}$ | $2.00822\times10^{-6}$ |
| 45 | $4n$ | Inherited | $1.38087\times10^{-4}$ | $1.15049\times10^{-5}$ |
| 45 | $8n$ | Inherited | $1.36173\times10^{-4}$ | $1.13440\times10^{-5}$ |
| 45 | $4n$ | Isolated product | $3.12936\times10^{-7}$ | $1.62674\times10^{-8}$ |
| 45 | $8n$ | Isolated product | $2.98775\times10^{-7}$ | $1.52334\times10^{-8}$ |

At 45 dimers the 2048-label aggregate bound fails for both origins on the isolated stock and for the zero origin on inherited stock. The alternate 65536-label detector clears both origins tested, while the uniform timing certificate starts at 131072. The omitted-parent comparisons remain inconclusive. Expanding the uniform certificate to the next budget, 262144, still gives positive computed all-origin excess on both stocks. At the cap 524288 the 45-dimer product bath misses at $8n$ once the complete timing implementation allowance is applied. At the selected resolution the synthetic lower bounds for the 45-dimer product are $2.41230\times10^{-7}$ and $2.33305\times10^{-7}$. The stored computed probabilities carry the finite result. [All controls and count summaries](results.json) · [Full event records](records.json.gz)

## Transfer to every original herald

The count tape begins after deterministic preparation of the upper or lower parent. For the alternative sharp-rail preparation, the four initial rail and exchange histories each have ideal weight $1/4$. During the native meter the bath links are shuttered and each admitted spectator dimer has exactly equal private energies on its two words. Both baths therefore retain their input law. At each exchange sign, adding the two rail histories supplies half the conditional model tape. If the difference between a native branch Kraus operator and its ideal is at most $b$ up to a common phase, the two rail histories together change any later event probability by at most $4b$. The original-herald excess bound is one half of the hot-start lower excess minus $8b$. This is a probability transfer through the implemented meter. The deterministic-start synthetic counts have their original denominators.

The verifier takes the actual dyadic times and matrix entries for all eight native words, including the parked guard pin. It uses a rational Taylor polynomial with an outward geometric remainder, repeated squaring with directed integer-grid errors, and a Frobenius bound after removing a common branch phase. The maximum Kraus discrepancy is $3.433\times10^{-16}$, giving an allowance below $1.373\times10^{-15}$ per exchange sign and event. Increasing the same private wait by $1/128$ certifies a discrepancy greater than 0.00287 on every branch. With the directed bound, the 45-dimer product bath at 131072 labels clears all origins by $8.13370\times10^{-9}$ at $4n$ and $7.61667\times10^{-9}$ at $8n$ **per original herald**. Both sizes of the former numerical allowance remain in the receipt. The inherited $10^{-8}$ exchange-event allowance gives an inconclusive bound there. The cap still misses on the product at $8n$. [Native meter and finite identity](../parent_preparation/README.md) · [Directed proof](certify_parent.py) · [Herald transfer](herald.json)

The full-band result removes the need to select one receiver phase label on this calibrated family. The original coarse failure remains recorded. The source law, guarded preparation, coherent timing controller, and ordinary parent scale retain their own ancestry. The local research uses the exposed guides plus the declared nearby layout cases and leaves the reserved measurements unopened.

## Replay

Use the author checkout's NumPy and SciPy environment from the workspace root. In a staged RER tree use the analogous path under `openwave/interval_echo/row_09/local_research`. Both layouts locate the model sources through the adjacent confirmation code, and accept `--rer PATH`.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
oph_row09_python=reverse-engineering-reality/.venv/bin/python
oph_row09_here=openwave/row_09/local_research
"$oph_row09_python" -B -W error "$oph_row09_here/audit.py"
python3 -I -B -W error "$oph_row09_here/verify.py" "$oph_row09_here/records.json.gz"
"$oph_row09_python" -B -W error "$oph_row09_here/herald.py"
"$oph_row09_python" -B -W error "$oph_row09_here/run.py" --output /tmp/row09-full-band.json.gz
python3 -B -W error "$oph_row09_here/summarize.py" /tmp/row09-full-band.json.gz /tmp/row09-full-band-results.json
~~~

The record-only check reads 2560 observer banks and recomputes 160 comparisons. It rejects a test modification that transfers all balanced clock-vacuum weight into the nonvacuum outcome while preserving the denominator. The independent Fourier audit sums all 625 paths in small clock registers and matches the diagonal amplitudes within $2.65\times10^{-15}$. It also exercises 64 origins at two resolutions on each measured length. The largest fixed-grid difference in total absolute probability is $2.275\times10^{-13}$. Full acquisition takes several minutes in the author environment. The decompressed full record SHA-256 is `11bf34286952e6fd155763129a1f42aa32a4b956cd2c15f3dc404cc927aff7af`.
