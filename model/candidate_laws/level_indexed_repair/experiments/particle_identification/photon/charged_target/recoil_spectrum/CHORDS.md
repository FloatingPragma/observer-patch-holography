# How small must the muon–tau recoil comparison be?

**If the three prepared targets are an electron, a muon and a tau, the muon–tau contrast can be at most 2.045% of the larger contrast involving the electron.** This prediction uses elastic photon scattering on three targets initially at rest, one common linear reciprocal-energy scale, and three reciprocal directions in one observer frame. It holds for every choice of the three angles. The [nine measured Level 202 prices](README.md#what-the-target-actually-pays) give contrasts of 2, 2 and 2 grants. In every assignment of the three names to the target preparations, at least one of the nine prices would have to change by **more than 0.48482 grants** to be compatible with this spectrum and these premises. [PDG mass inputs](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

### What an observer compares

On input arm $i$ and output arm $j$, record the outgoing inverse photon energy $K_{ij}$ in the same units. Each input arm must reproduce its incident inverse energy across the three choices of target. Each output must select the same target class across inputs. Form $D_{ij}=K_{ii}+K_{jj}-K_{ij}-K_{ji}$ from two returns and two crossed readings. This removes arbitrary additive input and output offsets. The measured baseline used the grants needed for observer 32676884 to pay its next task on the original source-1940 flight. The reciprocal-energy interpretation is the hypothesis under test. The [two reserved guide settings](SERIES.md#follow-up-forecast-after-the-first-held-test) independently test whether the same targets can explain a change in that task price.

Let $u_i$ be the outward unit bearing of arm $i$ and let $\mu_{ij}=M_iM_j/(M_i+M_j)$. With the common positive gain absorbed into the units, [elastic recoil](README.md#what-would-a-reciprocal-energy-detector-imply) gives

$$2\mu_{ij} D_{ij}=2(1-u_i\cdot u_j)=\|u_i-u_j\|^2.$$

The chord from the muon bearing to the tau bearing is at most the sum of the other two chords. Squaring and bounding both electron contrasts by their larger value gives

$$D_{\mu\tau}\le \rho\max(D_{e\mu},D_{e\tau}),\qquad
\rho=\frac{(\sqrt{\mu_{e\mu}}+\sqrt{\mu_{e\tau}})^2}{\mu_{\mu\tau}}.$$

Three distinct unit bearings give a strict triangle inequality. A line meets the unit sphere in at most two points. The ceiling is approached when the muon and tau directions lie on opposite sides of the electron direction along one great circle, with both angular distances shrinking in the ratio $\sqrt{\mu_{e\mu}}:\sqrt{\mu_{e\tau}}$. If the measured directions or gain are known, further constraints apply. Pairwise reciprocal responses alone need not realize three unit bearings in one frame.

The [Lean proof](LeptonChords.lean) takes the measured recoil relation on a common scale and derives the chord identity for two unit bearings, the three-bearing ceiling and the entrywise correction below. From RER's `Lean/` directory run `lake env lean -DwarningAsError=true` with the full path to that file.

### How large a price correction would be needed?

The central measured masses give $\rho=0.02044332725$ to the precision shown. Allowing each mass to range independently over its quoted uncertainty gives $0.02044326886<\rho<0.02044338565$. This is an interval calculation. For example, $\mu_{e\mu}/\mu_{\mu\tau}=e(m+t)/[t(e+m)]$ for masses $e<m<t$. This expression and its counterpart with $m,t$ exchanged increase with $e$ and decrease with either heavier mass on the quoted interval.

For either electron contrast $D_{ej}$, the original price table gives $D_{\mu\tau}-\rho D_{ej}=2(1-\rho)$. A compatible instrument must make this expression nonpositive for at least one $j$. The two contrasts share one diagonal entry, so the sum of the absolute coefficients on the individual prices is $4+2\rho$. If each of the nine prices moves by at most $\epsilon$, a necessary correction is $\epsilon\ge (1-\rho)/(2+\rho)$. Even the upper end of the mass interval requires more than 0.48482 grants. The [cycle comparison](README.md#what-the-work-price-table-can-and-cannot-weigh) uses only angular reciprocity and the unit diagonal. This stronger bound uses the common unit bearings as an additional premise.

Run `python3 -IBS chords.py` for the [exact interval arithmetic and control](chords.py). It reads the original bilateral receipts, checks every assignment of species, and accepts a constructed reciprocal-energy table at the terrestrial masses with three known bearings. A calibrated spectral measurement on the outgoing excitation and a bound on guide recoil remain necessary to apply this comparison to physical masses in the Level 202 reconstruction.
