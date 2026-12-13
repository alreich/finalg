"""Greatest common divisors, roots and irreducibility of polynomials.

These are the algorithms behind the Poly methods gcd, xgcd, lcm, monic, powmod, roots,
numeric_roots and is_irreducible.

Where they work
    gcd, xgcd, lcm     exact fields: QQ, QI and every finite field (finalg rings that
                       are fields, including those made by galois_field), and gcd also
                       over ZZ.  A gcd is monic over a field, and has a positive leading
                       coefficient over ZZ.  Floating-point coefficients are refused:
                       the Euclidean algorithm needs exact zero tests.
    roots              every finite ring (by trying each element), and ZZ and QQ (by the
                       rational root theorem).
    numeric_roots      ZZ, QQ, RR, ZI, QI, by NumPy.
    is_irreducible     finite fields (Rabin's test), QQ and QI (SymPy), and ZZ.
"""

from fractions import Fraction
from math import gcd as _int_gcd

from finalg.poly.rings import IntegerRing, QQ, RationalRing


def _prime_factors(n: int):
    factors, d = [], 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors


def _commutative(p, what):
    if not p.ring.is_commutative:
        raise TypeError(f"{what} is defined here only over commutative rings, not {p.ring!r}")


def _exact_field(p, what):
    ring = p.ring
    if not ring.is_exact:
        raise TypeError(f"{what} needs exact arithmetic, and {ring!r} rounds")
    if not ring.is_field:
        raise TypeError(f"{what} needs coefficients in a field, and {ring!r} is not one")


def monic(p):
    """p divided by its leading coefficient, which must be a unit (commutative rings)."""
    if p.is_zero():
        return p
    _commutative(p, "monic")
    ring = p.ring
    inverse = ring.inverse(p.leading_coefficient)
    if inverse is None:
        raise ValueError(f"The leading coefficient {ring.format(p.leading_coefficient)} is "
                         f"not a unit of {ring!r}")
    return p._new({d: inverse * a for d, a in p.items()})


def powmod(p, n: int, modulus):
    """p ** n reduced modulo modulus, by repeated squaring (n >= 0).  The leading
    coefficient of the modulus must be a unit."""
    if n < 0:
        raise ValueError("The exponent must not be negative")
    modulus = p._operand(modulus)
    if modulus is NotImplemented:
        raise TypeError("The modulus must be a polynomial")
    result = p._new({0: p.ring.one}) if p.ring.one is not None else None
    if result is None:
        raise ValueError(f"{p.ring!r} has no identity, so p ** 0 is not defined in it")
    result = result % modulus
    base = p % modulus
    while n:
        if n & 1:
            result = (result * base) % modulus
        n >>= 1
        if n:
            base = (base * base) % modulus
    return result


def _euclid(a, b):
    while not b.is_zero():
        a, b = b, a % b
    return a


def _lift_to_rationals(p):
    return type(p)({d: Fraction(c) for d, c in p.items()}, ring=QQ, var=p.var)


def _content(p) -> int:
    result = 0
    for _, c in p.items():
        result = _int_gcd(result, int(c))
    return result


def gcd(p, q):
    """The greatest common divisor, monic over a field and with a positive leading
    coefficient over ZZ; gcd(0, 0) is 0."""
    q = p._operand(q)
    if q is NotImplemented:
        raise TypeError("gcd needs two polynomials")
    p._check_ring(q)
    var = p._result_var(q)
    ring = p.ring
    if isinstance(ring, IntegerRing):
        if p.is_zero() and q.is_zero():
            return p._new({}, var)
        g = _euclid(_lift_to_rationals(p), _lift_to_rationals(q))
        g = monic(g)
        denominators = 1
        for _, c in g.items():
            denominators = denominators * c.denominator // _int_gcd(denominators, c.denominator)
        integral = {d: int(c * denominators) for d, c in g.items()}
        scale = 0
        for c in integral.values():
            scale = _int_gcd(scale, c)
        primitive = {d: c // scale for d, c in integral.items()}
        factor = _int_gcd(_content(p), _content(q))
        return p._new({d: factor * c for d, c in primitive.items()}, var)
    _exact_field(p, "gcd")
    return _with_var(monic(_euclid(p, q)), var)


def _with_var(p, var):
    return p._new(dict(p.items()), var)


def xgcd(p, q):
    """(g, s, t) with s*p + t*q == g, the monic gcd, over a field."""
    q = p._operand(q)
    if q is NotImplemented:
        raise TypeError("xgcd needs two polynomials")
    p._check_ring(q)
    _exact_field(p, "xgcd")
    var = p._result_var(q)
    one = p._new({0: p.ring.one}, var)
    zero = p._new({}, var)
    r0, r1, s0, s1, t0, t1 = _with_var(p, var), _with_var(q, var), one, zero, zero, one
    while not r1.is_zero():
        quotient = r0 // r1
        r0, r1 = r1, r0 - quotient * r1
        s0, s1 = s1, s0 - quotient * s1
        t0, t1 = t1, t0 - quotient * t1
    if r0.is_zero():
        return r0, zero, zero
    inverse = p.ring.inverse(r0.leading_coefficient)
    scale = p._new({0: inverse}, var)
    return scale * r0, scale * s0, scale * t0


def lcm(p, q):
    """The monic least common multiple over a field; lcm(p, 0) is 0."""
    q = p._operand(q)
    if q is NotImplemented:
        raise TypeError("lcm needs two polynomials")
    p._check_ring(q)
    _exact_field(p, "lcm")
    var = p._result_var(q)
    if p.is_zero() or q.is_zero():
        return p._new({}, var)
    return monic(_with_var(p, var) * (_with_var(q, var) // gcd(p, q)))


# ---------------- Roots ----------------

def _multiplicity(p, root):
    x = type(p).variable(p.ring, p.var)
    linear = x - root
    count = 0
    while not p.is_zero():
        quotient, remainder = p.divmod(linear)
        if not remainder.is_zero():
            break
        p, count = quotient, count + 1
    return count


def _integer_polynomial(p):
    """(integers a_0, ..., a_n, denominator) for a nonzero polynomial over ZZ or QQ with
    p == sum(a_i x^i) / denominator."""
    from math import lcm as _lcm
    coefficients = [Fraction(p[i]) for i in range(p.degree + 1)]
    denominator = 1
    for c in coefficients:
        denominator = _lcm(denominator, c.denominator)
    return [int(c * denominator) for c in coefficients]


def roots(p, multiplicities: bool = False):
    """The distinct roots of p in its ring, as a list, or as a dict {root: multiplicity}.

    Over a finite ring every element is tried (a root is an element r with p(r) == 0,
    evaluating with the coefficients on the left).  Over ZZ the roots are the integers
    and over QQ the rationals that the rational root theorem allows.  Roots come in
    increasing order over ZZ and QQ, and in the order of ring.elements over a finite ring.
    The zero polynomial has every element as a root, and is an error.
    Multiplicities need a commutative ring with an identity.
    """
    ring = p.ring
    if p.is_zero():
        raise ValueError("Every element is a root of the zero polynomial")
    if multiplicities:
        _commutative(p, "Multiplicities of roots")
        if ring.one is None:
            raise ValueError(f"{ring!r} has no identity, so multiplicities are not defined")
    if ring.elements is not None:
        found = [r for r in ring.elements if ring.is_zero(p.evaluate(r))]
    elif isinstance(ring, (IntegerRing, RationalRing)):
        found = _rational_roots(p, integers_only=isinstance(ring, IntegerRing))
    else:
        raise TypeError(f"Exact roots are found over finite rings, ZZ and QQ, not {ring!r}; "
                        f"numeric_roots gives approximate roots of numeric polynomials")
    if multiplicities:
        return {r: _multiplicity(p, r) for r in found}
    return found


def _rational_roots(p, integers_only):
    from sympy import divisors
    found = []
    low = min(d for d, _ in p.items())
    if low > 0:
        found.append(0)
    a = _integer_polynomial(p)[low:]          # strip the factor x**low; a[0] != 0
    for numerator in divisors(abs(a[0])):
        for denominator in ([1] if integers_only else divisors(abs(a[-1]))):
            if _int_gcd(numerator, denominator) != 1:
                continue
            for sign in (1, -1):
                candidate = Fraction(sign * numerator, denominator)
                value = Fraction(0)
                for coefficient in reversed(a):
                    value = value * candidate + coefficient
                if value == 0:
                    found.append(int(candidate) if integers_only else candidate)
    return sorted(set(found))


def numeric_roots(p):
    """The roots of p, with multiplicity, as a NumPy array found by numpy.polynomial's
    polyroots.  Only numeric rings (ZZ, QQ, RR, ZI, QI), and approximate."""
    if p.is_zero():
        raise ValueError("Every number is a root of the zero polynomial")
    from numpy.polynomial import polynomial
    return polynomial.polyroots(p.to_numpy("array"))


# ---------------- Irreducibility ----------------

def is_irreducible(p) -> bool:
    """True if p is irreducible: not zero, not a unit, and not a product of two
    non-units.  Decided over a finite field by Rabin's test, over QQ and QI by SymPy,
    and over ZZ, where a constant is irreducible if it is a prime or its negative,
    and a nonconstant polynomial if its coefficients have no common factor and it is
    irreducible over QQ (so 2*x + 2 is not)."""
    ring = p.ring
    if p.is_zero():
        return False
    if isinstance(ring, IntegerRing):
        if p.degree == 0:
            from sympy import isprime
            return isprime(abs(p[0]))
        return _content(p) == 1 and _sympy_irreducible(p.to_sympy())
    if ring.elements is not None:
        if not ring.is_field:
            raise TypeError(f"Irreducibility is decided over fields, and {ring!r} is not one")
        return _rabin(p)
    if isinstance(ring, RationalRing) or type(ring).__name__ == "QiRing":
        return p.degree > 0 and _sympy_irreducible(p.to_sympy())
    raise TypeError(f"Irreducibility is decided over finite fields, ZZ, QQ and QI, "
                    f"not {ring!r}")


def _sympy_irreducible(sympy_poly) -> bool:
    return bool(sympy_poly.is_irreducible)


def _rabin(p) -> bool:
    n = p.degree
    if n < 1:
        return False
    if n == 1:
        return True
    ring = p.ring
    q = len(ring.elements)
    f = monic(p)
    x = type(p).variable(ring, p.var)
    powers = []                   # powers[k-1] is x ** (q ** k) mod f
    h = x % f
    for _ in range(n):
        h = powmod(h, q, f)
        powers.append(h)
    if powers[n - 1] != x % f:
        return False
    for r in _prime_factors(n):
        if gcd(powers[n // r - 1] - x, f).degree > 0:
            return False
    return True
