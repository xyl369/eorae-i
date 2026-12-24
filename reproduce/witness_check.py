"""Independent audit of the sign-first ceiling, using Python standard library.

Run with python3 witness_check.py, no optimization flags.
The finite-sample type-I and type-II upper bounds use integer and rational
arithmetic. The final illustrative mean calculations use floating point.
All inputs below are theoretical design assumptions, not experimental data.
"""
from fractions import Fraction as Q
from math import factorial, isqrt, log, sqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def square_root_bounds(x, digits=34):
    assert x >= 0
    unit = 10**digits
    k = isqrt((unit * unit * x.numerator) // x.denominator)
    lower, upper = Q(k, unit), Q(k + 1, unit)
    assert 0 <= lower and lower * lower <= x <= upper * upper
    return lower, upper


def exp_bounds(x, order=15):
    assert abs(x) < 1
    center = sum(x**k / factorial(k) for k in range(order + 1))
    # The absolute tail is bounded by twice its first term, since the
    # ratio is at most |x|/(order+2) and decreases thereafter.
    err = 2 * abs(x) ** (order + 1) / factorial(order + 1)
    return center - err, center + err


def hyperbolic_bounds(x):
    assert 0 <= x < 1
    p0, p1 = exp_bounds(x)
    n0, n1 = exp_bounds(-x)
    return (p1 + n1) / 2, (p0 - n1) / 2, (p1 - n0) / 2


def log_upper(y):
    assert y > 0
    x = y - 1
    # Difference of quintic and log(1+x) has derivative x^5/(1+x)
    # and attains its minimum zero at x=0.
    return x - x * x / 2 + x**3 / 3 - x**4 / 4 + x**5 / 5


def prob_upper(log_bound):
    assert log_bound < 0
    b = -log_bound
    return 1 / sum(b**k / factorial(k) for k in range(41))


N, w = 140000, Q(3, 10)
t, u = Q(1, 100), Q(7, 1000)
threshold, ell = Q("0.257876"), Q("0.36")
integer_cutoff = (10 * threshold * N).__floor__() + 1
assert integer_cutoff == 361027

# Under the null, total predictable survival is bounded by N*ell.
# Conditional log MGFs are controlled through the endpoint chord followed
# by the arithmetic-geometric mean inequality, even with classical memory.
ct, _, st = hyperbolic_bounds(t)
cw, _, sw = hyperbolic_bounds(w * t)


def endpoint_upper(survival):
    f2 = (1 + Q(survival) ** 2) / 2
    return square_root_bounds(f2 * st**2 + 4 * sw**2)[1]


m0 = (ct + cw) / 2 + ((1 - ell) * endpoint_upper(0) + ell * endpoint_upper(1)) / 4
alpha = prob_upper(N * (log_upper(m0) - t * threshold))
assert alpha < Q("0.049961")

# Alternative conditional rates are those of the specified ideal design.
D, v, a = Q("0.60"), Q("0.90"), Q("0.90")
V_lower = square_root_bounds((1 - D**2) * v**2 * (1 + a**2) / 2)[0]
cu, su, _ = hyperbolic_bounds(u)
cwu, swu, _ = hyperbolic_bounds(w * u)
m1 = (cu + cwu) / 2 - D * swu / 2 - V_lower * su / 4
beta = prob_upper(N * (log_upper(m1) + u * threshold))
assert beta < Q("0.190806")
assert 1 - beta > Q("0.809194")


def upward(x, decimals=12):
    scale = 10**decimals
    k = (x.numerator * scale + x.denominator - 1) // x.denominator
    return f"{k // scale}.{k % scale:0{decimals}d}"


print("Exact rational certification")
print("N =", N, "cutoff for 10 sum(Y) + 3 sum(X) >=", integer_cutoff)
print("Null type-I upper bound", upward(alpha))
print("Design alternative type-II upper bound", upward(beta))
print("Power > 0.809194 under the specified design alternative.")
print("These bounds use no calibration error allowance.")

# Additional illustrations. No floating-point result is used above.
print("Design checks using floating point")
q_target = 0.8
eps = sqrt(2 * log(40) / 100000)
qL = q_target - eps
dL = 2 * qL - 1
target = 0.5 + 0.8 * 0.9 * sqrt(0.905) / 4
pointwise = 0.5 + sqrt((1 - dL**2) * (1 + 0.36**2) / 2) / 4
lo, hi = 0.0, 5.0
for _ in range(75):
    z = (lo + hi) / 2
    d0, d1 = z / sqrt(0.5 + z**2), z / sqrt(1 + z**2)
    if 0.64 * d0 + 0.36 * d1 < dL:
        lo = z
    else:
        hi = z
robust = 0.5 + (0.64 * sqrt(0.5 + z**2) + 0.36 * sqrt(1 + z**2) - dL * z) / 4
assert abs(0.64 * d0 + 0.36 * d1 - dL) < 1e-13
assert abs(robust - 0.5 - (0.64 * sqrt((1 - d0**2) / 2) + 0.36 * sqrt(1 - d1**2)) / 4) < 1e-13
print(f"Two margins, N=100000: q_L={qL:.10f}, P_L={target - eps:.10f}")
print(f"Pointwise survival ceiling={pointwise:.10f}, mean-only ceiling={robust:.10f}")
assert pointwise < target - eps < robust
print("N=1 physical-basis counterexample: no compensation and compensated values in F")
print(f"{sqrt(0.5):.10f} and {sqrt(41) / 9:.10f}")
