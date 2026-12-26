# Methods and data · Third edition

[Overview](README.md) · [English paper](Cosmology.pdf) · [French report](Audit-cosmologie-v2.pdf)

## Part II · Reconstruction and sign constraint

This section covers pages 18–23. The earlier conversion audit follows below and uses different parameters and a different clock. Its 25.62% concerns a present vacuum density target over an entire history. The new 24.3% concerns comoving mass consumed since z = 2.33. They cannot be combined.

Run the commands in README.md. Both studies use the survey snapshots listed in section 3 below. The new fit uses the full compressed DESI covariance in audit_v2.py. The optional six-point void score in liaison.py is a diagonal diagnostic only and never enters the fit or information criteria.

For $y=1+z$, $Y=E^2$, $A=(1-m)Y^b$, $D=1-bAC/Y$, implicit differentiation of $Y=my^3+AC$ gives

$$
Y'=(3my^2+AC')/D,\qquad
Y''=[6my+A(C''+2bC'Y'/Y+b(b-1)C(Y'/Y)^2)]/D.
$$

The normalized cumulative history uses a fixed reference clock. The coefficient per kg is a partial derivative keeping the reference normalization and matter term fixed. Changing the unknown fraction processed rescales the derivative inversely. No local volume or absolute coupling can be inferred.

In the alternative dust and vacuum interpretation, $X=Y-yY'/3$. The code checks $-X'$ against six central differences, with absolute tolerance 0.000001. The plotted transfer is divided by present critical density, H and y. It is not a measured flux.

| Check | Expected output |
|---|---|
| Unconstrained stellar fit | m = 0.3121092, b = 0.3225564, χ² = 48.9670 |
| Transfer zero | z = 1.09774 |
| Three constrained starts | m = 0.3128306, b = 0.1787913, χ² = 51.3623 |
| Dense sign check | Minimum around z = 0.21918 |
| Required / formed at z = 2.33 | 4.11567 for h = 0.6893 |

The sign restriction is enforced only on a redshift grid. The extra margin is numerical. No confidence interval for the zero crossing is implied. The reconstructed dust includes all pressureless matter. An independently measured accretion history, a local covariant transfer and perturbation tests are still missing.

The elasticity paper uses the existing finite-source quadrature and adds a differential acceleration test. The nuclear exercise uses [rational maps](https://arxiv.org/abs/hep-th/9705151) and SciPy mass constants. Its helium-4 scale is calibrated, so only deuterium and helium-3 are out-of-calibration checks.

## Part I · A mass-budget audit of collapse-driven acceleration

[Overview](README.md) · [French report](Audit-cosmologie-v2.pdf) · [Numerical model](audit_v2.py) · [Cross-check](independent_v2.py) · [Supernova test](supernova_v2.py)

## 1. Scope and hypotheses

The proposal is that a bound form of spacetime is released when matter breaks down during collapse. Its microscopic mechanism is unknown. The following two tests do not require treating that proposal as established.

**Volume addition.** Let a comoving domain have volume $V=V_0 a^3$. Assume $\dot V=\beta R$, where $R$ is processed mass per time in the domain and $\beta$ is added volume per mass. Direct differentiation gives

$$
\frac{\ddot a}{a}=\frac{1}{3V}\frac{d(\beta R)}{dt}-2H^2.
$$

During expansion, acceleration requires $d\ln(\beta R)/dt>2H$. A fixed yield with a declining rate fails this test if it accounts for all volume growth. It does not specify how an extra volume contribution would couple to an already expanding solution.

**Persistent component.** Set $p_X=-\rho_X c^2$ by assumption. In a spatially flat, radiation-free late-time model, the background equations conserve energy if matter loses exactly the energy entering X. Define $y=1+z$, $E=H/H_0$, $M=\Omega_{m0}$, $X=\rho_X/\rho_{c0}$ and $U$ as the matter per comoving volume converted between redshift z and today, in present critical units. With primes denoting redshift derivatives,

$$
E^2=(M+U)y^3+X,\quad U'=\frac{\eta S(z)}{\rho_{c0}H_0 y E},\quad X'=-y^3 U'.
$$

Initial conditions at redshift zero are $U=0$ and $X=1-M$. The scalar transfer describes a homogeneous average only. For a vacuum stress proportional to the metric the covariant exchange is constrained by the gradient of vacuum energy [Wands et al.](https://arxiv.org/abs/1203.6776). An event strictly behind a classical horizon cannot causally signal outside [Einstein Online](https://www.einstein-online.info/en/explandict/event-horizon/). No proposed mechanism here bypasses that obstruction.

## 2. Conversion and the missing reservoir

The baseline is $H_0=67.4$ km/s/Mpc, $M=0.315$, $\rho_{c0}=2.775\times10^{11}h^2$ solar masses per cubic Mpc and cutoff $Z=10$. These are reference choices using [Planck](https://arxiv.org/abs/1807.06209). In the distance fits M varies. We use $S$ in solar masses per year per comoving cubic Mpc and convert the rate H to inverse years.

| History | Rate as a function of y | Yield for X(Z)=0 | Fraction supplied at unit yield |
|---|---|---:|---:|
| [Madau & Dickinson, Eq. 15](https://arxiv.org/abs/1403.0007) | $0.015 y^{2.7}/[1+(y/2.9)^{5.6}]$ | 3.975 | 25.62% |
| [Madau & Fragos, Eq. 1](https://arxiv.org/abs/1606.07887) | $0.010 y^{2.6}/[1+(y/3.2)^{6.2}]$ | 5.553 | 18.35% |

The initial mass functions differ. This is a sensitivity test, not a confidence interval. A uniform change of S is exactly degenerate with the inverse change of yield. With S fixed in physical units, the closure yield scales as the cube of H₀. The inference of S itself would have to be recalibrated in a full analysis.

For $t=y^3$, the terms in $U'$ cancel, giving $dE^2/dt=M+U$. A positive transfer implies $E^2\ge My^3+1-M$. Thus for any stellar fraction between zero and one the following reference-clock bound survives the feedback of conversion on the expansion rate.

$$
\frac{X(0)-X(Z)}{1-M}\leq\frac{1}{(1-M)\rho_{c0}H_0}
\int_0^Z \frac{S(z)y^2}{\sqrt{My^3+1-M}}\,dz = 0.257804.
$$

This number uses MD14 and the baseline parameters. With a constant unit yield the coupled solution gives 0.256181. The full formal solution consumes 3.164 billion solar masses per comoving cubic Mpc. This is about 63 times the estimated [stellar black hole remnant stock](https://arxiv.org/abs/2110.15607). A stock is not the cumulative accreted mass. An extra mass equal to the [historical local supermassive black hole inventory](https://arxiv.org/abs/astro-ph/0405585) converted entirely at z=2 would supply about 0.013% of the target. Gas previously counted as stars must not be added twice.

### Why timing matters

In the formal solution, only 3.30% of the mass is processed above z=4, accounting for 33.00% of X. The physical density at transfer carries the weight $y^3$ for a persistent component. Multiplying MD14 by a continuous ramp from 1 at z=4 to a constant at z=5 through 10 requires a multiplier of 11.61 to reach closure with unit yield. This is an inverse requirement, not evidence of hidden stars. [JWST faint-source studies](https://arxiv.org/abs/2509.24881) depend on the luminosity limit.

An independent pulse at z=15 supplying the remaining unit-yield gap would require 15.68 million solar masses per cubic Mpc. Extrapolating MD14 from z=15 to 30 supplies only about 163,000 solar masses per cubic Mpc on the reference clock. Applying the actual redshift weights would cover 2.09% of that gap. This extrapolation is poorly constrained. Early production can mimic a constant initial component at low redshift.

[Croker et al.](https://arxiv.org/abs/2405.12282) discuss post-collapse accretion, different stellar histories, early formation and a different normalization. [Ahlen et al.](https://arxiv.org/abs/2504.20338) fit early and late observables with different assumptions. Their coefficients are not necessarily stellar fractions. These calculations are not a reproduction or a generic exclusion of their models.

### Baryon accounting

Assuming only baryons are removed, fix a projected primordial $B=0.0224/h^2$. The remaining abundance is $B-U(Z)$. At fixed present M the other matter sector must then be changed. Full conversion removes 50.90% of this projected budget. The integral of $(B-U(Z)+U(z))(1+z)/E(z)$ to z=1 is 58.2% of the no-transfer value for equal constant diffuse ionized fractions. This is a prospective electron-column test motivated by [FRB baryon inventories](https://arxiv.org/abs/2409.16952). No radio burst likelihood was fitted. A real comparison needs host and halo terms, gas fractions and selection effects.

## 3. Distance data and covariance

- [DESI DR2](https://arxiv.org/abs/2503.14738) and [Lyman-alpha analysis](https://arxiv.org/abs/2503.14739). The 13-element vector and covariance are transcribed from [CobayaSampler/bao_data at bb0c1c90](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2), files `desi_gaussian_bao_ALL_GCcomb_mean.txt` and `desi_gaussian_bao_ALL_GCcomb_cov.txt`. All 169 covariance elements were checked. The last pair is radial then transverse. We use the compressed Gaussian likelihood, not individual galaxies.
- [Earlier transcription](https://arxiv.org/abs/2506.17926), Table 1, for reconciliation only. Old and updated data are **never** added together.
- [Original Pantheon](https://arxiv.org/abs/1710.00845), [Binned_data at 7eb29dc8](https://github.com/dscolnic/Pantheon/tree/7eb29dc87ba223b4ec8457cd3cccba1216c36fb7/Binned_data). The supernova script accepts local `lcparam_DS17f.txt` and `sys_DS17f.txt` or reads these files from that revision. We add the statistical variances to the supplied systematic covariance. This is a compressed historical sample, not Pantheon+.

Writing $D=\int_0^z du/E(u)$ and $A=c/(H_0 r_d)$, the transverse, radial and isotropic predictions divided by the acoustic scale are $AD$, $A/E$ and $A(zD^2/E)^{1/3}$. For a prediction p at unit amplitude, data d and inverse covariance W,

$$
\hat A=\frac{p^T Wd}{p^T Wp},\qquad \chi^2=(\hat A p-d)^T W(\hat A p-d).
$$

For supernovae, a separate additive intercept is profiled against the residual of apparent magnitude minus $5\log_{10}[(1+z_{hel})D(z_{cmb})]$. The joint fit assumes independent samples and a common M in [0.20, 0.42]. There are 53 compressed observables, two nuisance normalizations and one matter fraction. No prior on the sound horizon is imposed. No CMB, growth or lensing likelihood is evaluated.

| Diagnostic | Reference χ² | Unit yield | Full conversion |
|---|---:|---:|---:|
| Previous 12 observations | 10.069 | 10.250 | 11.301 |
| Updated means only | 10.051 | 10.235 | 11.295 |
| Updated covariance as well | 9.905 | 10.106 | 11.192 |
| Full 13 including BGS | 10.271 | 10.598 | 12.169 |
| Full 13 with M fixed at 0.315 | 14.154 | 16.357 | 25.261 |
| Diagonal covariance only, for comparison | 11.120 | 11.435 | 12.888 |

The two bins at 0.510 and 0.706 contribute 8.04 of the reference 10.27. Removing any one tracer block and refitting gives a difference (full minus reference) between +0.94 and +2.24. Across the tested yield grid from 0 to 3.75, zero has the best BAO score. Differences in score between data sets of unequal size should not be read as model selection.

## 4. Statistical checks and reproducibility

Two parametric simulations use the respective best fits as generators. Each generates 20,000 Gaussian catalogues with the full covariance and refits the two shapes on 111 values of M, step 0.002, profiling A at each step. The random seed is 20261226. The grid gives Δχ² = 1.8982. The full model beats the reference in 33.55% of reference-generated catalogues and 66.77% of full-model catalogues. Under the latter, 6.56% give a difference at least as favourable to the reference as observed. These conditional rates are neither posterior model probabilities nor a global significance test.

A second diagnostic follows from $d^2E^2/dt^2=U'/(3y^2)\ge0$. Compare consecutive slopes of the inverse squared radial distance against $t$. The sign is independent of acoustic calibration. Four adjacent contrasts have marginal pulls of −0.93, +1.22, +0.30 and −0.26 relative to zero. Neighbouring contrasts share data. Their covariance is propagated with the Jacobian. Compare [Om diagnostics](https://arxiv.org/abs/0807.3548). A positive contrast alone would not demonstrate a black hole origin.

The main calculation uses DOP853 and Brent root finding. A second script iterates the integral equations with composite Simpson quadrature, whitens residuals by Cholesky decomposition and solves for A by least squares. At the same three fitted matter fractions, all χ² differences are below 4 × 10⁻⁸. This cross-check cannot detect a shared physical assumption.

| Generated files in generated-v2 | Contents |
|---|---|
| budget, epoch, early, pulse, baryons | Stellar supply, timing, early extrapolation, impulse and gas checks |
| fits, profile, omit, contributions | Reconciliation, yield grid, leave-one-group-out and tracer χ² |
| distances, contrasts, contrast_cov | Measured and fitted distances, convexity and covariance |
| mocks, supernova | Conditional simulations and optional joint fit |

All listed tables are CSV. The original theoretical discussion of stability, horizon causality and the limited Yukawa analogy is developed in the [French report](Audit-cosmologie-v2.pdf), sections 13–15. These working notes make no claim of peer review, observational discovery or novelty.
