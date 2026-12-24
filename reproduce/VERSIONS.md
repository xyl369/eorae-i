# Numerical supplement history

## Current manuscript

The reference run used CPython 3.12.12, NumPy 2.4.6, python-flint 0.9.0, mpmath 1.3.0, Matplotlib 3.11.2 and SciPy 1.18.1. The [runtime list](environment.txt) includes transitive dependencies. Plotting uses Matplotlib's Agg backend and embedded DejaVu fonts. No external fonts are required.

The current package adds the pulse and timing-cue certificates, exact checks of matched comparison parameters, an independent calculation in slope coordinates, and interval checks at each finite loss used in Figure 2. It records both angle and score data. The geometry diagram remains available as a supplementary figure. Figure 2 now covers timing gains. The older numerical witnesses remain separately labeled.

## Earlier version 0.2

The fixed-release examples, disclosure-order calculations, seven-site enumeration, virtual refinements, random trees and conservative timing bounds come from version 0.2. The six numerical transcripts for `values`, `readout`, `refinement`, `trees`, `timing` and `finite_wait` matched the earlier outputs byte for byte in the reference run. Figures 1 and 3 retain their original formulas and were regenerated in the common environment.

## Verification

The reference run reproduced the trial angle JSON and the main interval certificate exactly. A separate replay from the Python files alone regenerated the numerical outputs and the vector graphics. The figures contain no raster images. The finite-point interval checks, local numerical calculations, and analytic statements in the manuscript have different scopes as documented in [README.md](README.md).
