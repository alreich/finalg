"""Conversion between Poly and the polynomials of NumPy and SymPy.

NumPy and SymPy are imported only when a conversion is called.

NumPy (numeric coefficients only)
    Coefficients over ZZ, QQ and RR convert to float64 (or to complex128 for ZI and
    QI), so the conversion is exact only when the numbers are representable as floats.
    Pass dtype=object to keep the exact Python values.  A NumPy object that is read
    back gives a Poly over the ring you name, and an error where the numbers do not
    fit the ring (a 0.5 is not an integer).

SymPy (exact)
    ZZ, QQ, RR, ZI and QI correspond to the SymPy domains ZZ, QQ, RR, ZZ_I and QQ_I.
    A finalg ring with an identity and a prime number p of elements is the field
    Z_p, and corresponds to the SymPy domain GF(p).  Nothing else has a SymPy
    domain, and converting it is an error.
"""

from fractions import Fraction
from numbers import Integral

from finalg.poly.gint_rings import ZiRing, QiRing, _gint
from finalg.poly.rings import FloatRing, IntegerRing, RationalRing, infer_ring

_EXACT_FLOAT = 2 ** 53  # every integer up to this size is a float


# ---------------- NumPy ----------------

def _numpy():
    try:
        import numpy
    except ImportError as error:
        raise ImportError("Converting polynomials to NumPy needs the numpy package") from error
    return numpy


def _to_python_number(value, ring):
    """The coefficient as a Python int, Fraction, float or complex, or None."""
    if isinstance(ring, IntegerRing):
        return int(value)
    if isinstance(ring, RationalRing):
        return Fraction(value)
    if isinstance(ring, FloatRing):
        return float(value)
    if isinstance(ring, (ZiRing, QiRing)):
        return complex(value)
    return None


def to_numpy(poly, kind: str = "polynomial", dtype=None):
    """The polynomial as a NumPy object.

    kind="polynomial" (the default) gives a numpy.polynomial.Polynomial,
    kind="poly1d" a numpy.poly1d, and kind="array" the ndarray of coefficients.
    Coefficients are in ascending order of degree for "polynomial" and "array",
    and in descending order for "poly1d", as NumPy does it.  The zero polynomial
    gives the single coefficient 0.

    dtype is float64 for ZZ, QQ and RR and complex128 for ZI and QI.  An integer
    coefficient that a float cannot hold exactly (over 2**53) is an error unless
    you give dtype explicitly; dtype=object keeps the exact Python values.
    """
    np = _numpy()
    if kind not in ("polynomial", "poly1d", "array"):
        raise ValueError(f"kind must be 'polynomial', 'poly1d' or 'array', not {kind!r}")
    ring = poly.ring
    if _to_python_number(ring.zero, ring) is None:
        raise TypeError(f"NumPy polynomials need numeric coefficients (ZZ, QQ, RR, ZI or "
                        f"QI), not those of {ring!r}")
    complex_ring = isinstance(ring, (ZiRing, QiRing))
    values = [_to_python_number(poly[i], ring) for i in range(max(poly.degree, 0) + 1)]
    if dtype is None:
        if isinstance(ring, IntegerRing) and any(abs(v) > _EXACT_FLOAT for v in values):
            raise ValueError("An integer coefficient is too large for a float; give "
                             "dtype=object to keep it exact")
        dtype = np.complex128 if complex_ring else np.float64
    if np.dtype(dtype) == np.dtype(object):
        # Exact Python values: int, Fraction, float, or the gint object itself
        values = [poly[i] if complex_ring else v
                  for i, v in zip(range(len(values)), values)]
        coefficients = np.empty(len(values), dtype=object)
        coefficients[:] = values
    else:
        coefficients = np.array(values, dtype=dtype)
    if kind == "array":
        return coefficients
    if kind == "poly1d":
        return np.poly1d(coefficients[::-1])
    try:
        return np.polynomial.Polynomial(coefficients, symbol=poly.var)
    except TypeError:  # NumPy before 1.24 has no symbol
        return np.polynomial.Polynomial(coefficients)


def _check_max_denominator(max_denominator, ring):
    if max_denominator is None:
        return
    if isinstance(max_denominator, bool) or not isinstance(max_denominator, Integral) \
            or max_denominator < 1:
        raise ValueError(f"max_denominator must be a positive integer, not {max_denominator!r}")
    if not isinstance(ring, (RationalRing, QiRing)):
        raise ValueError(f"max_denominator applies only to the rings QQ and QI, not {ring!r}")


def _rational(x, max_denominator):
    """x as a Fraction.  A float is exact unless max_denominator is given, which makes it
    the nearest fraction with a denominator that small.  Other numbers are exact."""
    result = Fraction(x)
    if max_denominator is not None and isinstance(x, float):
        result = result.limit_denominator(max_denominator)
    return result


def _from_number(value, ring, max_denominator=None):
    """Convert one NumPy or Python number to an element of ring."""
    if hasattr(value, "item"):
        value = value.item()
    if isinstance(ring, IntegerRing):
        if isinstance(value, complex) and value.imag == 0:
            value = value.real
        if isinstance(value, float):
            if not value.is_integer():
                raise ValueError(f"{value!r} is not an integer")
            value = int(value)
        return ring.coerce(value)
    if isinstance(ring, RationalRing):
        if isinstance(value, complex) and value.imag == 0:
            value = value.real
        try:
            return _rational(value, max_denominator)  # a float converts exactly by default
        except (ValueError, OverflowError, TypeError) as error:
            raise ValueError(f"{value!r} is not a rational number") from error
    if isinstance(ring, FloatRing):
        if isinstance(value, complex):
            if value.imag != 0:
                raise ValueError(f"{value!r} is not real")
            value = value.real
        return float(value)
    if isinstance(ring, (ZiRing, QiRing)):
        gint = _gint()
        value = complex(value) if isinstance(value, (int, float, complex)) else value
        if isinstance(value, complex):
            parts = (_rational(value.real, max_denominator),
                     _rational(value.imag, max_denominator))
        else:
            return ring.coerce(value)
        if isinstance(ring, ZiRing):
            if any(p.denominator != 1 for p in parts):
                raise ValueError(f"{value!r} is not a Gaussian integer")
            return gint.Zi(int(parts[0]), int(parts[1]))
        return gint.Qi(*parts)
    return ring.coerce(value)


def from_numpy(cls, obj, ring=None, var: str = None, max_denominator: int = None):
    """The Poly of a NumPy polynomial, poly1d, array or sequence of coefficients.

    A plain array or sequence lists the coefficients in ascending order of degree
    (as numpy.polynomial does; numpy.poly1d lists them in descending order, which
    from_numpy knows when it is given a poly1d).  A numpy.polynomial.Polynomial must
    have its default domain and window, so that its coefficients are those of the
    variable itself.

    ring: if omitted, integer arrays give ZZ, float arrays give RR, and object
    arrays have their ring inferred from the objects; complex arrays need a ring
    (ZI or QI).  When ring is given, each number must belong to it exactly.  Floats
    convert to QQ (and QI) exactly, so 0.1 becomes 3602879701896397/36028797018963968,
    unless max_denominator is given: each float is then the nearest fraction whose
    denominator is at most that, as Fraction.limit_denominator gives (0.1 becomes 1/10
    for max_denominator=1000).  It applies only to the rings QQ and QI, and only to
    floats; integers and Fractions are unchanged.
    """
    np = _numpy()
    if isinstance(obj, np.poly1d):
        coefficients = list(obj.coeffs[::-1])
        var = getattr(obj, "variable", "x") if var is None else var
    elif isinstance(obj, np.polynomial.polynomial.Polynomial):
        if not (np.array_equal(obj.domain, obj.window)):
            raise ValueError(f"The domain {obj.domain} differs from the window {obj.window}, "
                             f"so the coefficients are those of a rescaled variable; use "
                             f"obj.convert() to make them those of the variable")
        coefficients = list(obj.coef)
        var = getattr(obj, "symbol", "x") if var is None else var
    elif hasattr(obj, "convert") and hasattr(obj, "domain"):  # Chebyshev, Legendre, ...
        raise TypeError(f"Only power-basis polynomials convert; convert a "
                        f"{type(obj).__name__} with obj.convert(kind=numpy.polynomial.Polynomial)")
    else:
        array = np.asarray(obj)
        if array.ndim != 1:
            raise ValueError(f"Expected a one-dimensional array of coefficients, got "
                             f"{array.ndim} dimensions")
        coefficients = list(array)
    if ring is None:
        kinds = {np.asarray(c).dtype.kind for c in coefficients}
        if kinds & {"c"}:
            raise ValueError("Complex coefficients need ring=ZI or ring=QI")
        if kinds <= {"b", "i", "u"}:
            from finalg.poly.rings import ZZ
            ring = ZZ
        elif kinds <= {"b", "i", "u", "f"}:
            from finalg.poly.rings import RR
            ring = RR
        else:
            ring = infer_ring(coefficients)
    _check_max_denominator(max_denominator, ring)
    return cls([_from_number(c, ring, max_denominator) for c in coefficients], ring=ring, var=var)


# ---------------- SymPy ----------------

def _sympy():
    try:
        import sympy
    except ImportError as error:
        raise ImportError("Converting polynomials to SymPy needs the sympy package") from error
    return sympy


def _prime_field(ring):
    """For a finalg ring that is the field Z_p, p and the maps int -> element and
    element -> int; otherwise None.

    A ring with an identity and a prime number p of elements is Z_p: the identity has
    additive order p, so its multiples k*1 are all the elements.
    """
    from finalg.poly.finalg_ring import FinalgRing
    if not isinstance(ring, FinalgRing) or ring.one is None:
        return None
    p = ring.algebra.order
    if p < 2 or any(p % d == 0 for d in range(2, int(p ** 0.5) + 1)):
        return None
    cache = ring.__dict__.get("_prime_field")
    if cache is None:
        to_element = [ring.int_multiple(k, ring.one) for k in range(p)]
        to_int = {e.name: k for k, e in enumerate(to_element)}
        cache = ring.__dict__.setdefault("_prime_field", (p, to_element, to_int))
    return cache


def to_sympy(poly, symbol=None):
    """The polynomial as a sympy.Poly, over the domain that corresponds to its ring.

    symbol is the SymPy generator, a Symbol or a name; by default the polynomial's
    variable.  See the module documentation for the rings that convert.
    """
    sympy = _sympy()
    ring = poly.ring
    if symbol is None:
        symbol = poly.var
    if isinstance(symbol, str):
        symbol = sympy.Symbol(symbol)
    degrees = range(max(poly.degree, 0), -1, -1)
    if isinstance(ring, IntegerRing):
        return sympy.Poly([sympy.Integer(poly[i]) for i in degrees], symbol, domain=sympy.ZZ)
    if isinstance(ring, RationalRing):
        return sympy.Poly([sympy.Rational(poly[i].numerator, poly[i].denominator)
                           for i in degrees], symbol, domain=sympy.QQ)
    if isinstance(ring, FloatRing):
        return sympy.Poly([sympy.Float(poly[i]) for i in degrees], symbol, domain=sympy.RR)
    if isinstance(ring, (ZiRing, QiRing)):
        def gaussian(c):
            return sympy.Rational(c.real) + sympy.I * sympy.Rational(c.imag)

        domain = sympy.ZZ_I if isinstance(ring, ZiRing) else sympy.QQ_I
        return sympy.Poly([gaussian(poly[i]) for i in degrees], symbol, domain=domain)
    field = _prime_field(ring)
    if field is not None:
        p, _, to_int = field
        return sympy.Poly([to_int[poly[i].name] for i in degrees], symbol, modulus=p)
    raise TypeError(f"{ring!r} has no SymPy domain (only ZZ, QQ, RR, ZI, QI and finalg "
                    f"rings that are Z_p for a prime p do)")


def _sympy_value(c, domain):
    """One SymPy coefficient as a Python int, Fraction, float or (re, im) pair."""
    sympy = _sympy()
    if domain.is_FiniteField:
        return int(c)
    if domain in (sympy.ZZ_I, sympy.QQ_I):
        re, im = c.as_real_imag()
        return (Fraction(int(re.p), int(re.q)), Fraction(int(im.p), int(im.q)))
    if domain == sympy.ZZ:
        return int(c)
    if domain == sympy.QQ:
        c = sympy.Rational(c)
        return Fraction(int(c.p), int(c.q))
    if domain.is_RealField:
        return float(c)
    raise TypeError(f"SymPy domain {domain} is not supported (use ZZ, QQ, RR, ZZ_I, QQ_I "
                    f"or GF(p))")


def from_sympy(cls, expression, ring=None, var: str = None, max_denominator: int = None):
    """The Poly of a sympy.Poly, or of a SymPy expression in one symbol.

    The ring is chosen by the SymPy domain: ZZ gives ZZ, QQ gives QQ, RR gives RR,
    ZZ_I gives ZI, QQ_I gives QI, and GF(p) gives the finalg field Z_p (made with
    generate_algebra_mod_n).  An expression is converted by sympy.Poly(expression),
    which finds its domain.  Give ring to choose another ring that holds the same
    numbers (QQ for integer coefficients, say, or a finalg ring that is Z_p); a
    number that does not belong to it is an error.  var defaults to the symbol's name.

    max_denominator, for ring=QQ (or QI) and floating-point (RR) coefficients, turns each
    float into the nearest fraction with a denominator at most that, as
    Fraction.limit_denominator does.  Without it a float converts exactly.
    """
    sympy = _sympy()
    p = expression if isinstance(expression, sympy.Poly) else sympy.Poly(expression)
    if len(p.gens) != 1:
        raise ValueError(f"Expected a polynomial in one symbol, not {len(p.gens)} ({p.gens})")
    if var is None:
        var = str(p.gens[0])
    domain = p.get_domain()
    if ring is None:
        ring = _default_ring(domain)
    values = [_sympy_value(c, domain) for c in reversed(p.all_coeffs())]
    field = _prime_field(ring)
    if domain.is_FiniteField and field is not None and field[0] != domain.mod:
        raise ValueError(f"The coefficients are modulo {domain.mod}, but {ring!r} has "
                         f"{field[0]} elements")
    _check_max_denominator(max_denominator, ring)
    return cls([_from_sympy_value(v, ring, max_denominator) for v in values], ring=ring, var=var)


def _default_ring(domain):
    from finalg.poly.rings import RR, QQ, ZZ
    from finalg.poly.gint_rings import QI, ZI
    sympy = _sympy()
    if domain == sympy.ZZ:
        return ZZ
    if domain == sympy.QQ:
        return QQ
    if domain.is_RealField:
        return RR
    if domain == sympy.ZZ_I:
        return ZI
    if domain == sympy.QQ_I:
        return QI
    if domain.is_FiniteField:
        from finalg import generate_algebra_mod_n
        from finalg.poly.finalg_ring import FinalgRing
        return FinalgRing(generate_algebra_mod_n(int(domain.mod)))
    raise TypeError(f"SymPy domain {domain} is not supported (use ZZ, QQ, RR, ZZ_I, QQ_I "
                    f"or GF(p))")


def _from_sympy_value(value, ring, max_denominator=None):
    field = _prime_field(ring)
    if field is not None:
        p, to_element, _ = field
        if not isinstance(value, int):
            raise ValueError(f"{value!r} is not an element of Z_{p}")
        return to_element[value % p]
    if isinstance(ring, (ZiRing, QiRing)):
        re, im = value if isinstance(value, tuple) else (_rational(value, max_denominator), Fraction(0))
        gint = _gint()
        if isinstance(ring, QiRing):
            return gint.Qi(re, im)
        if re.denominator != 1 or im.denominator != 1:
            raise ValueError(f"{re}+{im}j is not a Gaussian integer")
        return gint.Zi(int(re), int(im))
    if isinstance(value, tuple):  # a Gaussian number in a ring without i
        re, im = value
        if im != 0:
            raise ValueError(f"{re}+{im}j is not an element of {ring!r}")
        value = re
    if isinstance(ring, IntegerRing):
        if isinstance(value, (Fraction, float)):
            if value != int(value):
                raise ValueError(f"{value} is not an integer")
            value = int(value)
        return ring.coerce(value)
    if isinstance(ring, RationalRing):
        return _rational(value, max_denominator)
    if isinstance(ring, FloatRing):
        return float(value)
    return ring.coerce(value)
