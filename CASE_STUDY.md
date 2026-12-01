# Case study: two-area aggregate power system with delayed feedback

## Purpose and setup

The example tests whether a history-based coordinate extracts the selected inter-area mode and whether left/right modal coupling predicts responses to different input and output channels. The complete equations, matrices, parameters, and numerical conventions are given in [README.md](README.md). This is an illustrative aggregate model with an explicit algebraic tie-line constraint, not a standard four-machine benchmark.

All response errors below use the interval **0–10 s**. The main experiment uses a consistent constant initial history and a Gaussian active-power pulse in Area 1. The selected spectral set contains the inter-area conjugate pair in 0.5–1.5 Hz:

$$\lambda_k=-0.3054555171\pm j6.4470470252\ \mathrm{s}^{-1}.$$

Its frequency is 1.026079 Hz and damping ratio is 4.7326%. Eight finite roots are identified in the stated search rectangle, matching the two contour root counts. The relative right/left characteristic residuals are $5.57\times10^{-17}$ and $1.50\times10^{-17}$; the numerical pairing matrix differs from the identity by $4.37\times10^{-8}$ in Frobenius norm.

## History-based modal projection

The coordinate extracted from the full DDE trajectory using the history pairing is compared with an independent scalar modal integration. Their relative sampled-coordinate error is $2.8934\times10^{-8}$. Changing the history quadrature from 301 to 601 points changes the coordinate by $8.6597\times10^{-8}$ in relative norm. Using only the current boundary term $w_k^HTx(t)$ increases the relative error to 5.2921%. The inset of Fig. 1(a) highlights this difference at the first positive peak. The boundary term alone is therefore insufficient for accurate modal extraction in this example.

## Output reconstruction and the omitted dynamics

The retained conjugate pair reconstructs the real outputs as

$$\hat y(t)=2\Re(Cv_kz_k(t)).$$

Fig. 1(b) compares reconstructed tie-line power with the full simulation. Its relative time-domain $L^2$ error is 0.302684%, rounded to **0.303%**. The corresponding speed reconstruction errors are **51.3664% and 62.4315%**. Thus, accurate extraction of a selected coordinate does not imply that all outputs are accurately reconstructed by that pair alone.

In particular, the omitted nonoscillatory root near $-0.294112684\ \mathrm{s}^{-1}$ contributes predominantly common-speed motion. Its contribution is present in the full speed responses but absent from the inter-area-pair reconstruction. The example reports the residual through measured reconstruction errors; it does not assume an exponential residual decay bound.

## Input and output coupling

The columns $b_1,b_2$ of $B$ represent incremental active-power input channels in Areas 1 and 2. Under the stated normalization,

$$|w_k^Hb_1|=11.3213981,\qquad |w_k^Hb_2|=7.9250130.$$

Separate zero-history simulations apply the same pulse to each channel. The sampled peak modal-coordinate magnitudes are 0.0079690948 and 0.0055783905, matching the scalar-equation predictions 0.0079690949 and 0.0055783906. Their ratio is approximately 1.4286, as predicted by the input-coupling magnitudes. This measures modal excitation under equal inputs, not guaranteed closed-loop damping improvement.

The rows $c_1^H,c_2^H$ of $C$ select the two speed deviations, which have identical physical units. Their modal output coefficients are

$$|c_1^Hv_k|=0.7964374,\qquad |c_2^Hv_k|=0.5431779.$$

An unforced simulation initialized with the target pure-mode history confirms the predicted speed-amplitude ratio of 1.4662552. The pure-mode output error is $4.64\times10^{-9}$. Fig. 2 compares predicted and simulated ratios, separately normalized to the second input channel and the second speed channel.

## Concise manuscript description

The retained spectral set contains the inter-area conjugate pair $\lambda_k=-0.30546\pm j6.44705\ \mathrm{s}^{-1}$, corresponding to 1.0261 Hz and a damping ratio of 4.7326%. As shown in Fig. 1(a), the history-based modal coordinate agrees with the independently integrated scalar modal equation to a relative error of $2.89\times10^{-8}$ over 0–10 s. Omitting the history integral and using only the boundary term increases this error to 5.29%, demonstrating that the boundary term alone is insufficient for accurate modal extraction. Fig. 1(b) shows a relative tie-line power reconstruction error of 0.303%. The larger speed errors reflect omitted common-speed dynamics outside the selected band. Identical pulses applied separately to the two input channels produce peak modal-coordinate magnitudes of 0.0079691 and 0.0055784, consistent with $|w_k^Hb_1|=11.3214$ and $|w_k^Hb_2|=7.9250$. A pure-mode experiment confirms the speed-output amplitude ratio of 1.4663 predicted by $|c_1^Hv_k|/|c_2^Hv_k|$. Fig. 2 compares these modal predictions with simulation results, normalized within each channel group.

## Reproducibility and limitations

The numerical results were generated with MATLAB R2023a using `-nojvm`; MATLAB code analysis passed. `verify_results.py` independently checks the saved matrices, normalization, errors, and channel ratios. Python only renders the final figures and checks saved data. Platform-dependent rounding is expected at the last reported digits.

The model validates isolated simple finite modes of an exactly eliminable descriptor system. It does not establish general high-index DDAE theory, completeness of an infinite modal expansion, or an optimal feedback controller. See the scope statement in the README.
