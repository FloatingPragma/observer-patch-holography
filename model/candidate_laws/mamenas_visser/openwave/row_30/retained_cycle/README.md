# Row 30 · Spatial transport and temporal phase on a native twelve-port cycle

OpenWave records 🚧 for M10 at revision [88bc2174](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#oph-m10). Its criterion asks for an emergent $\omega^2=k^2+m^2$ for matter waves. The local Mamenas–Visser grade is **Partial**, and the filing verdict for this experiment is **HOLD**. The [translated guide](../phase_shell/README.md) supplies a finite Klein–Gordon shell. With the guide removed, retaining and servicing the actual comparison outputs transports a marked excitation and gives a different, exactly measurable temporal response.

In two simulated laboratories, **131,255 and 131,078 of 1,048,576 localized launches** arrived outside the starting dimer after one cycle. The corresponding independent-stock releases gave zero arrivals. On spatially phased releases the temporal interference contrast decayed at a rate fixed by the measured wavelength. For a mode with one winding the two-cycle contrast was about 0.563. Any undamped single-frequency interpretation of its one-cycle contrast would require about 0.125. Both laboratories resolve this difference. [Observer records](records.json) · [Design, supplied instruments and falsifiers](DESIGN.md)

| Held quantity | Finite prediction | Simulated lab A | Simulated lab B |
| --- | ---: | ---: | ---: |
| Outside starting dimer, per original localized launch | 1/8 | 131,255 / 1,048,576 | 131,078 / 1,048,576 |
| Central dimer, same release | 1/4 | 261,943 / 1,048,576 | 261,891 / 1,048,576 |
| Central dimer with intermediate location read | 1/8 | 131,239 / 1,048,576 | 130,556 / 1,048,576 |
| Cosine recurrence residual at one winding | 7/16 | [0.42009, 0.45872] | [0.41944, 0.45807] |
| Cosine recurrence residual at two windings | 15/16 | [0.92931, 0.94861] | [0.92722, 0.94658] |
| Changed-comparison temporal Y contrast at two windings, one cycle | 3/8 | 0.37638 | 0.37570 |

The displayed residual intervals are rounded outward and have simultaneous coverage of at least 99% across the registered family, conditional on the specified simulation and instruments. Raw signed contrasts have a simultaneous radius of 0.004830. The localized arrivals count every original start, including releases stopped by the first negative sign. The sector and phase readers use two orthogonal levels in the same native triplet. The experiment uses one cell, prepared coherent launches, a chosen matching schedule, retained comparison outputs, and a supplied joint mode analyzer. The [freeze](PREREG.json) binds the local producer and source before drawing these records. No public G1 preregistration was made.

## From a native cross sign to the observer's two-time test

The actual circuit follows physical ports $0,1,5,4,2,3,9,8,6,7,10,11,0$. Neighboring sites in this order share a seam in the icosahedral cell. A dimer consists of one of its six disjoint consecutive pairs. A visit compares the same two material stocks by a sharp SWAP sign and retains both outputs. On the surviving positive record the squared contrast clips to zero for every pair of independent ancillary self signs. Every following native service therefore acts as the identity on the two enrolled levels. This explicit stock choice allows later pairs to be correlated. Their SWAP sign is a comparison on the actual joint preparation. [Specification](../../../SPEC.md) · [Complete two-register and circuit check](test_retained_cycle.py)

On amplitudes $x,y$ for the two possible positions of the mark, the positive sign sends each amplitude to $(x+y)/2$. A site outside the pair is unaffected. A complete cycle first services the six seams between dimers and then the six seams within them. If $a_j$ is the amplitude on the symmetric one-mark mode of dimer $j$, the surviving release returns
\[
a'_j=\frac{a_{j-1}+2a_j+a_{j+1}}{4},\qquad
a'_j=\lambda(q)a_j,\qquad
\lambda(q)=\frac{1+\cos q}{2}=\cos^2(q/2)
\]
where the second and third equalities refer to a spatial harmonic with phase $q$ per dimer. This argument applies to any even simple cycle with these two matchings and this booking. Independent joint X/Y readings on two adjacent dimers resolve the spatial phase on each of the six native windings. The localized release starts at one dimer. After one cycle its surviving amplitudes are $1/4,1/2,1/4$ on the preceding, starting and following dimers. The outside-arrival probability is consequently $1/8$. Recording the intermediate site removes the two paths' interference at the central dimer. [Finite factor identity](RetainedCycle.lean) · [Exact rational and full-tensor checks](test_retained_cycle.py)

For the temporal reading, a reference observer prepares a balanced coherent superposition of the vacuum arm and a marked mode. A joint detector recombines these arms on the released material at the recorded stop. Encode its two clicks as $+1,-1$ and an orthogonal or refused outcome as zero. Its X and Y means return the real and imaginary parts of the amplitude relative to the all-blank reference. All-arm acceptance on a spatial mode after $n$ cycles is $(1+\lambda^{2n})/2$. The marked arm alone has success probability $\lambda^{2n}$. For $0<\lambda<1$ the temporal response is real, positive, and equal to $\lambda^n$ at every stop. Thus the inferred phase advance is zero at both moving wavelengths. Conditioning on admission changes contrast magnitude and preserves that phase. At the dark winding $q=\pi$ the mark has zero survival after the first complete cycle. Assigning a temporal phase there would require a surviving mark.

The OPH finite phase-shell theorem takes a spatially linked, oscillatory temporal recurrence as its premise. Even allowing equal populations at opposite real frequencies, its temporal cosine must obey $C_2=2 C_1^2-1$ when $C_0=1$. Here $C_1=\lambda$ and $C_2=\lambda^2$. Their recurrence residual is $1-\lambda^2>0$ for $0\leq\lambda<1$. This supplies an exact obstruction on this instrument at every partially attenuating winding, with the dark case separately identified. Counting landed marks alone would miss it. The family of finite statements about the [guided phase shell](../phase_shell/PhaseShell.lean) and its [OPH recurrence](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) retain their own domains. [Proof excluding a real frequency](RetainedCycle.lean)

## Which changes can the instrument distinguish?

On fresh independent comparison stocks the delivered localized mark stays on the starting dimer throughout the positive branch. Independent sacrificial signs can still stop the run. The retained-stock release gives detected off-dimer arrivals after one, two and four cycles. Recording the first intermediate site retains the mark and halves the coherent central return at the first cycle. Both controls use the same sites, launch and terminal counter. [Complete pulse counts](records.json)

The changed law keeps the same two public signs, endpoints and endpoint-exchange symmetry. Its positive comparison has amplitude one in the symmetric subspace and $i/2$ in the antisymmetric subspace. Its negative comparison has amplitude $\sqrt3/2$ in the antisymmetric subspace. These operators give a complete instrument. With the same release, booking and Ramsey observer its one-cycle imaginary contrast is $(1-\lambda)/2$. Both laboratories detect about 0.375 at winding two and 0.50 at the native dark winding. The controls distinguish a temporal phase the receiver can see from the native attenuation. Other signs followed beyond the registered stop, other retained-stock controllers and other seam schedules have different premises. A native positive-frequency band and its measured energy–momentum relation on the same propagating matter would address the remaining row clause. [Changed-law and dark records](records.json)

## Reading the records and replaying the packet

Every bank has 1,048,576 starts and three individually retained categorical trial indices included in its histogram. The two spatial clicks precede the outside outcome. In each temporal bank the X or Y clicks precede the admitted orthogonal outcome, followed by each possible first negative seam in temporal order. For the pulse, the first negative seam bins precede the 12 terminal port bins in cycle order. For an intermediate location read the first six failure bins are shared. For each of the 12 possible recorded locations in cycle order, subsequent failure bins precede the 12 terminal port bins. The supplied reference never substitutes its own time coordinate for a recorded cycle completion.

Run from the reverse-engineering-reality root. The producer rechecks the frozen source and returns byte-identical records. The separate standard-library headline reads only the deposited counts, constructs the rational dimer walk and checks the population, quadrature and recurrence results. A third check uses physical SWAPs on the full $2^{12}$ tensor of the two enrolled levels and compares every category in every temporal bank.

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_30.retained_cycle --check
python3 -B model/candidate_laws/mamenas_visser/openwave/row_30/retained_cycle/headline.py
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_30/retained_cycle
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_30/retained_cycle/RetainedCycle.lean)
~~~
