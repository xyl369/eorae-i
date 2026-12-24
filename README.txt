Optimal storage and readout of a dephasing qubit with delayed classical information
EORAE-I  |  Numerical archive  |  Version 1.0.0  |  24 December 2026
Xiaoyi Li  |  Independent Researcher, Chengdu, China
ORCID https://orcid.org/0009-0000-0482-2376

Cite this software and its numerical results as version 1.0.0.
Software and results  https://doi.org/10.5281/zenodo.25596775
Companion preprint    https://doi.org/10.5281/zenodo.25596851
Reference [49] in the preprint identifies Reproducibility.zip.
See CITATION.cff for the software citation.

Licenses
  Copyright (c) 2026 Xiaoyi Li
  The Python source files are licensed under the MIT License (LICENSE).
  The numerical results, figures and reproduction instructions are
  licensed under Creative Commons Attribution 4.0 International
  (CC BY 4.0). See https://creativecommons.org/licenses/by/4.0/
  Third-party dependencies retain their own licenses.

Contents
  reproduce/ contains input definitions, Python scripts, dependency
  versions, numerical tables, interval certificates and test transcripts.
  figures/ contains order.pdf, scaling.pdf and seven.pdf for the paper,
  plus geometry.pdf for a separate geometric illustration.

Verification
  Before running, change to this directory and run
    shasum -a 256 -c SHA256SUMS.txt    (macOS)
    sha256sum -c SHA256SUMS.txt       (Linux)
  Use a writable working copy. Follow reproduce/README.md to set up
  CPython 3.12 and the specified dependencies. From this directory run
    python -B reproduce/run_all.py
  The driver overwrites the generated results and figures. File metadata
  and floating-point residuals may vary across systems.

Scope
  OpenAI Codex assisted with mathematical development, implementation,
  numerical checks and plotting. Google Antigravity assisted with
  critical review. Inputs are specified in the code. Numerical checks
  test selected instances and cannot establish a universal bound on
  adaptive strategies. There are no experimental measurements.
