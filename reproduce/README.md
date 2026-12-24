# EORAE-I numerical supplement

The scripts reproduce the three manuscript figures, numerical examples, finite-point interval certificates and two independent calculations of the timing scores. All inputs are specified in code. The figures describe mathematical predictions. There are no experimental records, downloaded data or fitted parameters.

## Run

Use a writable copy of the source and run these commands from `reproduce/`. The reference interpreter is CPython 3.12.12.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B run_all.py
```

On Windows, activate the environment with `.venv\Scripts\activate`. The [direct dependencies](requirements.txt) are pinned. [environment.txt](environment.txt) lists the reference Python packages and can be used in place of `requirements.txt`. After installation, the scripts run offline with no TeX installation or display. Keep assertions enabled. The driver regenerates each numerical transcript, [angles.json](angles.json), [scaling.csv](scaling.csv) and the PDFs in the sibling `figures/` directory. A failed assertion or subprocess stops the driver.

For a clean replay, copy only the Python files into an empty `reproduce/` directory and run the driver there with the installed interpreter. The driver creates `../figures/` as needed. The Python files do not read manuscript files.

## Scoring conventions

- Every trial contributes to its assigned test. The path constraint is evaluated on path trials. Detection probability is evaluated on all discrimination trials, including all observed histories. No successes are conditioned on a filter passing.
- Write $D=2q-1$, $A=\sqrt{1-D^2}$ and $V=4(P_{\rm det}-1/2)$. The timing examples report $F=V/A$ for $q<1$. An increment $\Delta F$ corresponds to $25A\Delta F$ percentage points, or $20\Delta F$ at $q=0.80$. Figures 1 and 3 display probabilities in percent. Figure 2 displays normalized score differences.
- The timing examples assume one stored qubit, independent pure dephasing, arbitrary finite classical records and a locked initial path answer. The clock seed is independent of the preparation, initial device randomness and noise. Later records may depend on clock messages. Each contraction factor is the transverse survival over its interval. The signal axes have weights $2/3$ and $1/3$, in that order.
- In the two-time example without a cue, the factors are $a,b$. In the four-way comparison they are $\eta,a,b$ and the first two combine to $c=\eta a$ in the absence of a cue. A timing cue identifies only the release time. It supplies no state or label information. The names `beacon` in the interval transcripts and `cue` in Figure 2 describe the same protocol.

## Figures and numerical checks

| Figure | Calculation | Reference result |
|---|---|---|
| [1. Disclosure order](../figures/order.pdf) | [readout.py](readout.py) propagates the density matrices, path instrument, channels and decisions. [values.py](values.py) evaluates the formulas. | At $q=0.80$, $v=a=0.90$ and $ab=0.35$, axis first gives 67.12366783% and sign first gives 63.48499166%. The difference is 3.63867617 percentage points. |
| [2. Timing gains](../figures/scaling.pdf) | [check_limits.py](check_limits.py) calculates scores and asymptotic coefficients. [certify_scaling.py](certify_scaling.py) encloses the scores. [scaling.py](scaling.py) computes differences before reducing precision for plotting. | The second parameter set contributes 14 markers per curve from $10^{-5}$ to $0.2$. Panel (a) shows $\Delta F$. Panel (b) shows $10^3\Delta F/\delta^n$, with $n=3,2,2$ in legend order. Lines join sampled points. |
| [3. Seven sites](../figures/seven.pdf) | [values.py](values.py) enumerates all 30 labeled Fano layouts and all 900 ordered pairs. | The fixed and randomized low-information guarantees are $3/4$ and $4/5$. The randomized quantum and fully calibrated classical curves cross at $q=0.7645751311$. |

[figures.py](figures.py) generates Figures 1 and 3 and the optional [geometry plot](../figures/geometry.pdf). Disclosure order, uncertain release time and erasure layouts describe three distinct tasks.

## Timing certificates

The first nine records in [certificate.txt](certificate.txt) use $p=0.8$, $a=0.9$, $\cos\phi=0.1$ and vary $b$. The other four records form two matched comparisons at $b=0.001$. The following numbers are rounded values of $F$.

| Case | $(p,\eta,a,\cos\phi)$ | Static | Blind | Cue | Announced |
|---|---|---:|---:|---:|---:|
| 1 | $(0.8,0.999,0.9,0.1)$ | 0.926648655409 | 0.927659273902 | 0.928620860279 | 0.928631590780 |
| 2 | $(0.5,0.99,0.75,0.08)$ | 0.839851962451 | 0.840264210375 | 0.842297102951 | 0.842420807657 |

[angles.py](angles.py) solves trigonometric stationarity equations at 60 decimal digits. Each JSON row contains the identifier, first contraction, two remaining contractions, early probability, signal-angle cosine, initial angle and two branch rotations in radians. [certificate.py](certificate.py) checks parameter matching by exact rational arithmetic, then uses Arb at 256 bits. Trial angles supply feasible lower bounds. Tangents to the square roots and to a maximum-eigenvalue function give upper bounds on the entire reduced convex hull. A separate disk tangent handles the static and announced scores. The internal upper minus lower bound is below $10^{-58}$ in $F$ for every reported optimization. Printed intervals include additional rounding at display precision.

[check_limits.py](check_limits.py) independently solves the four optimizations in tangent coordinates with 90-digit arithmetic, without reading the JSON or importing the certificate. It tests gradient residuals, negative definite Hessians, a finite-loss derivative identity and two curvature identities. Its [transcript](check_limits.txt) compares the rescaled increments for $\delta=1-b$ against the independently evaluated coefficients $C_3$, $\rho_* C_2$ and $(1-\rho_*)C_2$. The largest relative discrepancies at $\delta=10^{-12}$ are $4.073\times10^{-12}$ and $3.639\times10^{-12}$.

[scaling.csv](scaling.csv) contains both cases at 18 losses each. Its columns give the case and parameters, four scores, five trial angles in radians and three predicted coefficients. Read score columns as high-precision decimals before subtraction. At the smallest loss, converting scores to binary64 before subtraction can erase every gain.

[certify_scaling.py](certify_scaling.py) applies the Arb bounds anew using the CSV angles. It checks the entire grid, strict order at each point and agreement of all 144 scores within $10^{-58}$ absolute error and all 108 gains within $10^{-18}$ relative error. [The output](certify_scaling.txt) reports intervals for the gains. These bounds cover finite parameter points. The proofs in the manuscript establish the reduction from physical instruments, the strict inequalities on a continuum and the asymptotic orders at fixed remaining parameters.

## Additional checks

| Script | Scope |
|---|---|
| [timing.py](timing.py) and [finite_wait.py](finite_wait.py) | Earlier conservative feasible and upper bounds at $b=0$, with a rational interpolation check for a single last channel at $b=0.001$. Use the main certificate for optimal values. |
| [verify.py](verify.py) | Independent conservative bounds using a specified cue strategy and a blind upper bound, plus an asymptotic trial pulse at $a=0.9$ without a cue. The pulse is a feasible witness. |
| [refinement.py](refinement.py) | Seed 23122026. Tests the auxiliary Kraus refinement on 224 histories, including rank-deficient and endpoint cases. The virtual labels are inaccessible to the receiver. |
| [trees.py](trees.py) | Seed 20261223. Tests 7,500 common-readout arrays and 2,048 adaptive trees. The angular grid provides a feasible benchmark. Random trials give consistency checks only. |
| [values.py](values.py) and [readout.py](readout.py) | Regular axes, a two-intervention identity and legacy fixed-count, independent-trial design margins. For the manuscript test, use the next row. |
| [coordinates.py](coordinates.py) | Checks the local trace and centered Gram updates, the singular-value bounds and the fair-coin design of Sec. VII. The 100000-trial margins are calculated at the design means. |

Each numerical script has a corresponding plain-text transcript except `angles.py`, whose output is JSON. Small floating-point residuals, font subsets and PDF metadata may vary by system. Compare the mathematical checks and displayed values across platforms. See [VERSIONS.md](VERSIONS.md) for reference versions and replay details.


## Statistical checks

The driver also runs witness_check.py (standard library only). It verifies the fixed-horizon design in Appendix F with rational upper bounds on error probabilities. The nominal design does not allocate error for calibration. The clipping test in coordinates.py includes all-path and all-decision extreme samples.
