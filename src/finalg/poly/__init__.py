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
>>> q, r = divmod(Poly([-6, 1, 1, 1]), Poly([1, 1]))   # p == q*d + r, deg r < deg d
>>> print(q, '|', r)
1 + x^2 | -7
>>> print(Poly.from_roots([1, 2, 3]).derivative())
11 - 12*x + 3*x^2
>>> Poly([1, 0, -2]).to_sympy()                    # NumPy and SymPy conversions
Poly(-2*x**2 + 1, x, domain='ZZ')
>>> print(Poly([-1, 0, 1]).gcd(Poly([2, 3, 1])))    # greatest common divisor
1 + x
>>> print(Poly([6, -5, 1]).roots())                 # exact roots
[2, 3]
>>> galois_field(2, 3).order                       # a finite field, as a finalg Field
8
"""

from finalg.poly.rings import (CoefficientRing, IntegerRing, RationalRing, FloatRing, ZZ, QQ, RR,
                               infer_ring, register_inference)
from finalg.poly.polynomial import Poly
# Importing this module also registers the inference of finalg rings
from finalg.poly.finalg_ring import FinalgRing
# The rings of the optional packages gint and hyprat.  Importing these modules does not
# import gint or hyprat, which are imported only when such a ring is used.
from finalg.poly.gint_rings import ZiRing, QiRing, ZI, QI
from finalg.poly.hyprat_rings import HyRing, HuRing, HU
from finalg.poly.quotient import quotient_ring, find_irreducible, galois_field

__all__ = ["Poly", "CoefficientRing", "IntegerRing", "RationalRing", "FloatRing", "ZZ", "QQ",
           "RR", "FinalgRing", "ZiRing", "QiRing", "ZI", "QI", "HyRing", "HuRing", "HU",
           "quotient_ring", "find_irreducible", "galois_field",
           "infer_ring", "register_inference"]
