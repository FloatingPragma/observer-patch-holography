# Four rates can identify the photon field and a charged-lepton gauge sector together

Send the same neutral beam ensemble to two independently enrolled matter channels. Measure the four reduced rates \(L_1,R_1,L_2,R_2\) on one calibration. If \(L_i=R_i\) in both channels and \(R_1\ne R_2\), the [finite rate theorem](../RATES.md) places every populated neutral mode on the photon line. The ratio of the very same right rates can also select a colourless charged probe, before its mass is known.

This conclusion assumes the minimal neutral current, one-cell exterior matter, and a fixed charge on each probe channel. Independently establish each oriented weak doublet member, right singlet, and relative scalar weight \(q_R=q_L+3\sigma\), where \(q=6Y\) and \(T_{3L}=\sigma/2\). Establish common gains, efficiencies, incident sampling and denominators across the four settings. A common incident mixture is allowed. Copies of a probe with the same weights also give the same readings. [Weak-population test](LADDER.md) · [Relative central-weight test](CENTRAL.md) · [Exterior table and field dictionary](../../../../../../../Lean/Screen/MatterGrammarIndexBridge.lean#L32)

### Read the two right rates

The singlet rate is \(R_i=Kq_{Ri}^2\) for common \(K=\langle|g'b|^2\rangle/36>0\). The nonzero magnitudes in the [matter table](../../../../../../../Lean/Screen/BaryonDimensionSix.lean#L26) are 2, 4, 6. Only 6 is colourless. Let \(F=R_{\rm hi}/(R_{\rm hi}+R_{\rm lo})\), with positive total.

| \(F\) | Compatible magnitudes (high, low) | Reading |
|---|---|---|
| \(1/2\) | (2,2), (4,4), (6,6) | The two right rates coincide |
| **\(9/13\)** | **(6,4)** | **The higher-rate probe is colourless** |
| \(4/5\) | (4,2) | Both probes carry colour |
| **\(9/10\)** | **(6,2)** | **The higher-rate probe is colourless** |
| \(1\) | (2,0), (4,0), (6,0) | An enrolled neutral singlet leaves the higher magnitude ambiguous |

For either bold reading, if the higher-rate probe is the **lower** doublet member, then \(q_R=q_L-3=-6\) and \(q_L=-3\). Its left and right electromagnetic weights are both \(Q=T_3+Y=-1\). For the upper member the pair is \((q_L,q_R)=(3,6)\), giving \(Q=+1\). The sign uses the independently oriented scalar and ladder. No absolute probe charge or beam strength was measured to obtain it. [Formal proof on the exterior table and mixed-probe bounds](LeptonRate.lean)

For simultaneous rate intervals and an established ordering, the allowed fraction runs from \(H_{\rm lo}/(H_{\rm lo}+L_{\rm hi})\) to \(H_{\rm hi}/(H_{\rm hi}+L_{\rm lo})\), where \(H,L\) denote the high and low **right** rates. Intersect with the table. An interval of width less than \(1/10\) contains at most one code. For example \(H\in[35,37]\), \(L\in[15,17]\) permits only \(9/13\). An empty intersection challenges the calibration or roster. Use the [chiral differences and their uncertainties](../RATES.md#a-common-mixture-of-pulses) separately to bound the beam’s mean squared Z component.

### What survives unresolved probe charges?

Suppose every constituent has a scalar-linked **nonzero** charge, with the same distribution in its left and right trials, sampled independently of the common beam. The oriented integer \(X=\sigma q_R\) then takes the positive values 2, 4, 6. In each channel let \(\mu=\langle X\rangle\) and \(v=\langle X^2\rangle\). The right rate is \(K v\). The left-minus-right difference in the [common-beam identity](../RATES.md#a-common-mixture-of-pulses) becomes \(D_i=S+(\mu_i/3)C\), with the same mismatch power \(S\ge0\) and interference term \(C\) in both channels.

**A right-rate ratio greater than \(5/4\) certifies distinct means.** On the three allowed charges, direct substitution gives \(\max(6X-8,10X-24)\le X^2\le8X-12\). Average these inequalities. At equal means the largest ratio of the two second moments is at most \((8\mu-12)/\max(6\mu-8,10\mu-24)\le5/4\), by checking the endpoints of the two linear segments meeting at \(\mu=4\). Thus two zero chiral differences above this ratio force \(C=0\) and then \(S=0\). This certifies the photon field at all three distinct nonzero table ratios even for these impure probes.

The strict boundary matters. An equal mixture of magnitudes 2 and 6 and a pure 4 both have mean 4. Their second moments are 20 and 16. In units \(g=g'=b=1\), the off-line beam \(a=-5/3\) makes both chiral differences zero at exactly \(5/4\). For finite errors, use a lower bound \(x>5/4\) on the observed right-rate ratio. The same envelopes give \(8(\mu_{\rm hi}-\mu_{\rm lo})\ge(x-5/4)v_{\rm lo}\ge4(x-5/4)\). Eliminating \(C\) therefore gives \(S\le12(\epsilon_{\rm hi}+\epsilon_{\rm lo})/(x-5/4)\) when \(|D_i|\le\epsilon_i\).

At \(F=9/13\), an unresolved higher-rate probe can consist entirely of coloured lower members. Combine shares \(5/12\) of \(q_R=-4\) and \(7/12\) of \(-2\) and use a pure \(-2\) lower-rate probe. On the photon line their mean squared weights are 9 and 4. Both chiral equalities and the same rate fraction hold. An independently calibrated absolute \(K\) could distinguish these means from 36 and 16.

The extreme \(F=9/10\) is stronger. If every constituent of both probes has nonzero charge on this roster and samples the same beam independently of charge, each mean \(q^2\) lies in \([4,36]\). A ratio of nine forces the higher-rate population entirely onto magnitude 6 and the lower entirely onto 2. More generally its magnitude-6 fraction is at least \(\max(0,(R_{\rm hi}/R_{\rm lo}-4)/5)\), since the other constituents contribute at most 16. An uncounted neutral fraction in the lower-rate channel defeats this bound.

The electron, muon and tau share the negative charged-lepton gauge assignment. One generation and several identical copies cannot be distinguished by these current rates. A physical electron identification still needs spin and the independently calibrated lightest charged-lepton rest energy on the same tracked excitation. Identifying a counted photon also needs its transverse radiation and energy–frequency response. Level 202 has yet to supply the four calibrated chiral readings on those probes. [Family ambiguity](../../families/lines/identity/README.md) · [Current Level 202 evidence](../RATES.md#what-the-level-202-observers-have-measured) · [Exact table and controls](lepton.py) (`python3 -IBS lepton.py`).
