"""Conservative bounds by affine interpolation in a single final dephasing channel."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

b = Q(1, 1000)
passive = (1 - b) * Q(".926892") + b
causal = (1 - b) * Q(".928754") + b
assert passive == Q(".926965108") < Q(".927899")
assert causal == Q(".928825246") < Q(".928864")
print("passive <", float(passive), "causal <", float(causal))
