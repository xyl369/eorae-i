# EORAE-I · Optimal storage and readout of a dephasing qubit with delayed classical information

[Xiaoyi Li](https://orcid.org/0009-0000-0482-2376) · Version 1.0.0 · 24 December 2026

[Preprint](https://doi.org/10.5281/zenodo.25596851) · [Archived software and results](https://doi.org/10.5281/zenodo.25596775) · [Numerical guide](reproduce/README.md)

A receiver has one qubit that loses coherence while waiting for classical information. How much does the order of disclosure matter? Can a signal that reveals only the time of release improve the receiver’s decisions?

The two questions have different baselines. At a path success target of $q=0.80$, the model gives the following examples.

| Comparison | Prediction | Calculation |
|---|---|---|
| Disclosure order, Table I | For $v=a=0.90$ and $ab=0.35$, revealing the axis first gives 67.1237% detection success. Revealing the sign first gives 63.4850% at the same deadline. The gain is **3.639 percentage points**. | [Protocol replay](reproduce/readout.txt) · [Figure 1](figures/order.pdf) |
| Timing information, Table II, second parameter set | A cue during storage reveals the release time. The gain over optimal control without that cue is **0.040658 percentage points**. | [Interval certificates](reproduce/certificate.txt) · [Timing parameters](reproduce/README.md#timing-certificates) |

The calculations use theoretical inputs. No experimental measurements were collected. The interval bounds apply at specified parameter values. The preprint gives the proofs for general finite adaptive strategies under the model assumptions.

## Reproduce the results

Start in the root of a writable copy. Before running the scripts, verify the 41 files listed in [SHA256SUMS.txt](SHA256SUMS.txt). The manifest covers the archived numerical package, excluding the manifest itself. This GitHub guide and Git configuration files are separate.

```sh
shasum -a 256 -c SHA256SUMS.txt   # macOS
# On Linux use sha256sum -c SHA256SUMS.txt
```

The reference interpreter is CPython 3.12.12. The following commands install the [reference environment](reproduce/environment.txt) and run all 15 scripts.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r reproduce/environment.txt
python -B reproduce/run_all.py
```

Keep Python assertions enabled. After installation the scripts run offline without a display or TeX. The driver overwrites generated tables, transcripts and figures. A successful run prints `All checks passed.` PDF metadata and small numerical residuals can vary across platforms.

The [numerical guide](reproduce/README.md) explains the scoring convention, the [scaling data](reproduce/scaling.csv), the [timing curves](figures/scaling.pdf) and the [seven-site comparison](figures/seven.pdf). The [archive notes](README.txt) describe the scope of the checks and the use of AI tools.

## Cite this version

For the theory and proofs, cite the preprint. For calculations or figures, also cite the software record identified by reference [49] in the preprint. [CITATION.cff](CITATION.cff) provides its machine-readable citation.

- Xiaoyi Li (2026). *Optimal storage and readout of a dephasing qubit with delayed classical information*. Version 1.0.0. Zenodo. [doi.org/10.5281/zenodo.25596851](https://doi.org/10.5281/zenodo.25596851)
- Xiaoyi Li (2026). *EORAE-I numerical software and results for optimal storage and readout of a dephasing qubit with delayed classical information*. Version 1.0.0. Zenodo. [doi.org/10.5281/zenodo.25596775](https://doi.org/10.5281/zenodo.25596775)

## Licenses

The Python source files use the [MIT License](LICENSE). The numerical results, figures and reproduction instructions use [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Third-party dependencies retain their own licenses.
