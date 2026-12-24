"""Verify all finite-loss CSV scores by interval bounds, using only the trial angles.
The asymptotic coefficients and the continuum limit are separate analytical claims.
"""

import csv
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path

from certificate import R, anglemax, certificate

if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

PARAMS = {"1": (".8", ".999", ".9", ".1"), "2": (".5", ".99", ".75", ".08")}
DELTAS = {Q(k, 10**j) for k in (1, 2, 5) for j in range(2, 6)}
DELTAS.update({Q(1, 5), Q(1, 10), *(Q(1, 10**i) for i in (6, 8, 10, 12))})
labels = ("F_stat", "F_blind", "F_cue", "F_ann")
angle_names = ("alpha_blind", "beta_blind", "alpha_cue", "beta_early", "beta_late")


def certify(row):
    key = row["case"]
    assert tuple(row[k] for k in ("p", "eta", "a", "cos_phi")) == PARAMS[key]
    p, eta, a, d = map(R, PARAMS[key])
    delta = R(row["delta"])
    alpha, beta, k, u, v = (R(row[name]) for name in angle_names)
    b, c = 1 - delta, eta * a
    static = anglemax(c, p, d, b)
    blind = certificate(c, R(1), b, p, d, alpha, R(0), beta)
    cue = certificate(eta, a, a * b, p, d, k, u, v)
    ann = p * anglemax(c, R(1), d, R(1)) + (1 - p) * anglemax(c * b, R(1), d, R(1))
    assert static < blind < cue < ann
    scores = (static, blind, cue, ann)
    # Arb radii also cover cancellation when the smallest gain is ~1e-39.
    for label, value in zip(labels, scores):
        assert abs(value - R(row[label])) < R("1e-58")
    increments = [right - left for left, right in pairwise(scores)]
    for j, interval in enumerate(increments):
        from_csv = R(row[labels[j + 1]]) - R(row[labels[j]])
        assert abs(from_csv / interval - 1) < R("1e-18")
    print(key, row["delta"], *(inc.str(17) for inc in increments))
    return key, Q(row["delta"])


def main():
    print("case delta (blind-stat) (cue-blind) (ann-cue) [Arb, F units]")
    with (
        Path(__file__).with_name("scaling.csv").open(encoding="ascii", newline="") as f
    ):
        keys = [certify(row) for row in csv.DictReader(f)]
    assert len(keys) == len(set(keys))
    assert set(keys) == {(case, delta) for case in PARAMS for delta in DELTAS}
    print(
        f"{len(keys)} rows, {4 * len(keys)} scores, {3 * len(keys)} strictly positive increments."
    )
    print(
        "CSV discrepancies vs interval bounds: scores < 1e-58 absolute, gains < 1e-18 relative."
    )
    print(
        "Finite parameter points only. Physical optimality uses the analytical reduction."
    )


if __name__ == "__main__":
    main()
