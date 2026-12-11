"""Univariate polynomials over a ring.

>>> from finalg import generate_algebra_mod_n
>>> from finalg.poly import Poly, FinalgRing
>>> p = Poly([-2, -4, 1])                          # integer coefficients
>>> p * p
Poly([4, 16, 12, -8, 1])
>>> print(p)                                      # text, written and parsed
-2 - 4*x + x^2
>>> Poly("-2 - 4*x + x^2") == p
True
>>> z4 = FinalgRing(generate_algebra_mod_n(4))     # coefficients in a finalg ring
>>> q = Poly(['1', '2'], ring=z4)
>>> q ** 2                                         # 2 is a zero divisor in Z4
Poly(['1'], ring=FinalgRing(<R4>))
"""

from finalg.poly.rings import CoefficientRing, IntegerRing, ZZ, infer_ring, register_inference
from finalg.poly.polynomial import Poly
# Importing this module also registers the inference of finalg rings
from finalg.poly.finalg_ring import FinalgRing

__all__ = ["Poly", "CoefficientRing", "IntegerRing", "ZZ", "FinalgRing", "infer_ring",
           "register_inference"]
