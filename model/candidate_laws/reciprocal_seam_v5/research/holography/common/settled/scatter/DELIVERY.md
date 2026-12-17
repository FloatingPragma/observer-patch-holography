# Detecting the action and the coordinate together

[Plan](DELIVERY_PLAN.md) · [Experiment](delivery.py) · [Counts](delivery.json) · [Tests](test_delivery.py) · [Local phase](CLOCK.md) · [Independent load](LOAD.md) · [Changes of direction](FRAMES.md) · [Modular comparison](ECHO.md)

**2a.** In the first [radial survey](README.md) the source tag precedes a reset. Here the late price and the angle are read on the same delivered signal. The flip slope at BD was **0.999996**, the arriving action slope **0.999942**, in units of the single-arm price. A sharp intermediate mark destroys the slope. **2b.** This establishes a density of delivered action on an ensemble of angular preparations. Its relation to a local stress on a metric reconstructed by different observers is a further identification.

## Same neutral from opening to readout

Use [the registered eight-home preparation](README.md#which-records-are-compared) on v5 Level 202 shot 0, fork 204. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Keep all losses in the denominator of the relevant instrument. Read the BD arm sharply, use one BD visit and score the endpoint change. It is fair on either BD input. The AC alternative prepares the symmetric X+ on AC with empty helpers **before** the experiment. It can retry on a sharp failure. The choice of a symmetric inactive preparation is essential. There is no subsequent reset to a common state.

On DB, AC, XZ, UT write $d_j$ for the normalized pair difference and $P_j$ for its projector. Simultaneous exposure gives
$$
 H=\epsilon I+A,\qquad \epsilon=2/108,\qquad A=2kP,\quad P=\sum_{j=0}^3P_j,\quad k=\pi/4.
$$
Each pair visit gives a relative $-i$ on its difference. The actual [generator](delivery.py) has this decomposition on all eight alternatives with the common electric term counted once. The price on either sharp D or B is $k$, and on X+ it is zero. On a primary with BD probability $p$, $E[A]=kp$.

Each completed mixing move acts identically on the two members of its selected pairs. Each phase visit preserves pair parity. Their products commute with $P$, so the price is preserved at completed word boundaries. A single unpaired BA visit fails this identity, has commutator norm $\sqrt2 k$ and raises the idle price to $k/2$. Preservation says nothing about zero work in internal routing. [A return phase](CLOCK.md) tests conservation without using final signs.

For an X, Y or Z setting, apply the corresponding high-bit analyzer. Select one of four pairs uniformly. Require the other six positions empty. Transfer the two retained sites coherently to AC and use the two-vacancy X test. The odd outcome, resolved by selected pair, has effect $P_j/4$ before pulling it back through the analyzer. The even outcome is the complementary projector on that pair divided by four. Elsewhere has probability $3/4$. The sum of odd effects multiplied by $8k$ is exactly $A$. **The price estimator retains misses.** Only the angular mean is conditioned on the odd result.

The odd part of either sharp endpoint starts on the first logical pole up to a phase. Following the recorded word its probability in the two high-bit bins for axis $i$ is
$$
 \Pr(\text{odd},\pm)=\frac p{16}(1\pm u_i).
$$
The calibrated price density of each branch is $kp(1\pm u_i)/2$. Each sign refers to a held measurement outcome. A controller cannot assign it by looking up a location from the preparation alone.

## Held comparison

Use the same 65,536 lists of 64 rounds as in the [shell test](README.md). A new random stream gives $2^{20}$ offered primaries per axis at $p=1/2$ for the angular calibration. On independent copies use 8192 trials per word at each of $p=1/4,3/4$. Price the early slope by four times the difference of flip frequencies and the late slope by 16 times the difference of odd frequencies. For a proper comparison keep the kernel fixed while changing the source fraction.

| Quantity | Measured | Prediction |
|---|---:|---:|
| First and last action slopes | .999996 and .999942 | 1 |
| Late Z branch difference weighted by the reconstructed Z coordinate | .199778 | .199862 for these words, .2 in the limit |
| Same early tag used without resolving a final branch | −.003480 | 0 in the limit |
| Earliest and latest slopes weighted at $R=.75$ | .096657 and .096680 | .096666 for these words |
| Late slope with terminal position marked before parity | −.00000069 | 0 |
| Late slope with an ordinary sharp AC alternative | −.00002039 | 0 |

Indeed $E[u u_z]=(0,0,1/5)$ for the uniform ball. The two nulls put half the weight in the odd sector on **every** primary, destroying the price difference. A price measured in one of these configurations would be misidentified by the original estimator. On the five cuts, conditional on calibrated signs, the paired difference score $16\,1_{\rm odd}-4\,1_{\rm flip}$ has span 20. For peak sampled kernel $c$, $m=65536$, $b=8192$, the joint Hoeffding error is $20c\sqrt{\ln(10/10^{-5})/(mb)}$. At .75 it is .00145. The [receipt](delivery.json) also reports the separate sign shift and empirical standard errors. These tests use the exact factorization of the joint conditional probabilities, including even reports and misses.

The [independent two-neutral load](LOAD.md) distinguishes alternate phase orders with equal visit counts and identical sharp position distributions. This closes a local action-transfer question for the prepared guide. [The second speed test](FRAMES.md) excludes a simple interpretation of its raw aperture counts as homogeneous stress in every frame. A sampling correction suffices for an integral over settings. A pressure or proper-time measurement still has to agree on the same cells.
