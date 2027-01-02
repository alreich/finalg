"""Univariate polynomials over a CoefficientRing.

This module does not depend on the rest of finalg.
"""

from collections.abc import Mapping
from numbers import Integral

from finalg.poly.rings import CoefficientRing, infer_ring
from finalg.poly.text import format_terms, latex_terms, parse_terms


class Poly:
    """An immutable polynomial in one variable over a ring.

    This is a formal polynomial: two polynomials are equal if their coefficients
    are equal, even if, over a finite ring, other polynomials define the same
    function (see same_function).  The variable commutes with the coefficients,
    but the coefficients need not commute with each other.

    **Scalars in arithmetic.**  ``p + c``, ``p - c`` and ``p * c`` accept anything that
    ``ring.coerce`` accepts.  An int ``n`` times a polynomial is the n-fold sum, which
    exists even in rings without a multiplicative identity.  Because scalars need not
    commute with the coefficients, ``c * p`` and ``p * c`` can differ.

    **Division.**  ``divmod(p, d)``, ``p // d`` and ``p % d`` divide with remainder, and
    need the leading coefficient of ``d`` to be a unit of the ring (so ZZ[x] polynomials
    can be divided by monic ones, or by ``-x + 3``, but not by ``2*x + 1``).  They give the
    quotient ``q`` and the remainder ``r`` with ``p == q * d + r`` and ``deg r < deg d``,
    and they are unique.  Over a noncommutative ring the divisor can also stand on the
    left of the quotient, ``p == d * q + r``; ``p.divmod(d, side="left")`` gives that
    division (as Julia's ``d \\ p`` does, while "right", the default, is ``p / d``).

    Parameters
    ----------
    coeffs : iterable, mapping or str
        Either the coefficients in ascending order of degree, [a0, a1, a2, ...],
        a mapping {degree: coefficient}, or text such as "-2 - 4*x + x^2" in the
        format that str(p) writes (see finalg.poly.text).  Text is parsed over
        ring, which is the integers if omitted.
    ring : CoefficientRing, optional
        If omitted, it is inferred from the coefficients.
    var : str, optional
        The name of the variable, "x" by default.  When parsing text, the
        default is the variable that the text uses, if it is a single letter.
    """

    __slots__ = ("_terms", "_ring", "_var")

    __iter__ = None  # Otherwise p[n] would make iteration over p run forever

    def __init__(self, coeffs=(), ring: CoefficientRing = None, var: str = None):
        if isinstance(coeffs, str):
            if ring is None:
                ring = infer_ring(())
            if var is not None and ring.reserves(var):
                raise ValueError(f"{var!r} cannot be the variable, because it is already "
                                 f"a symbol of {ring!r}")
            terms, found = parse_terms(coeffs, ring, var)
            pairs = list(terms.items())
            var = found if var is None else var
        else:
            if isinstance(coeffs, Mapping):
                pairs = list(coeffs.items())
            else:
                pairs = list(enumerate(coeffs))
            for degree, _ in pairs:
                if not isinstance(degree, Integral) or degree < 0:
                    raise ValueError(f"A degree must be a non-negative integer, not {degree!r}")
            if ring is None:
                ring = infer_ring(c for _, c in pairs)
        if var is None:
            var = "x"
        if not isinstance(var, str) or not var.isidentifier():
            raise ValueError(f"The variable name must be an identifier, not {var!r}")
        if ring.reserves(var):
            raise ValueError(f"{var!r} cannot be the variable, because it is already "
                             f"a symbol of {ring!r}")
        terms = {int(degree): ring.coerce(c) for degree, c in pairs}
        self._set(terms, ring, var)

    def _set(self, terms, ring, var):
        """Store the nonzero terms.  The coefficients must be elements of ring."""
        terms = {d: c for d, c in terms.items() if not ring.is_zero(c)}
        object.__setattr__(self, "_terms", terms)
        object.__setattr__(self, "_ring", ring)
        object.__setattr__(self, "_var", var)

    def _new(self, terms, var=None):
        """A polynomial over the same ring, skipping the checks in __init__."""
        result = object.__new__(Poly)
        result._set(terms, self._ring, self._var if var is None else var)
        return result

    @classmethod
    def parse(cls, text: str, ring: CoefficientRing = None, var: str = None):
        """The polynomial written as text, e.g. Poly.parse("a1 + x + a3*x^2", ring=r).

        This is the same as Poly(text, ring, var); see the class documentation and
        finalg.poly.text for the format.  Raises ValueError if text is not a
        polynomial over ring."""
        if not isinstance(text, str):
            raise TypeError(f"Expected a str, not {type(text).__name__}")
        return cls(text, ring=ring, var=var)

    @classmethod
    def monomial(cls, coeff, degree: int, ring: CoefficientRing = None, var: str = "x"):
        """The polynomial coeff * var**degree."""
        return cls({degree: coeff}, ring=ring, var=var)

    @classmethod
    def variable(cls, ring: CoefficientRing = None, var: str = "x"):
        """The polynomial var.  The ring must have a multiplicative identity."""
        ring = infer_ring(()) if ring is None else ring
        if ring.one is None:
            raise ValueError(f"{ring!r} has no multiplicative identity, so {var!r} "
                             f"by itself is not a polynomial over it")
        return cls({1: ring.one}, ring=ring, var=var)

    def __setattr__(self, name, value):
        raise AttributeError("Poly is immutable")

    def __delattr__(self, name):
        raise AttributeError("Poly is immutable")

    def __reduce__(self):
        return Poly, (self._terms, self._ring, self._var)

    # ---------------- Accessors ----------------

    @property
    def ring(self) -> CoefficientRing:
        """The ring that the coefficients belong to."""
        return self._ring

    @property
    def var(self) -> str:
        """The name of the variable."""
        return self._var

    @property
    def degree(self) -> int:
        """The highest degree with a nonzero coefficient; -1 for the zero polynomial."""
        return max(self._terms, default=-1)

    @property
    def leading_coefficient(self):
        """The coefficient of the highest degree term; zero for the zero polynomial."""
        return self[max(self.degree, 0)]

    def __getitem__(self, degree: int):
        """The coefficient of var**degree."""
        if not isinstance(degree, Integral):
            raise TypeError(f"A degree must be an integer, not {degree!r}")
        if degree < 0:
            raise IndexError("A degree cannot be negative")
        return self._terms.get(degree, self._ring.zero)

    def items(self) -> list:
        """The (degree, coefficient) pairs of the nonzero terms, in ascending order."""
        return sorted(self._terms.items())

    def coefficients(self) -> list:
        """All coefficients from degree 0 up to the degree of the polynomial."""
        return [self[d] for d in range(self.degree + 1)]

    def is_zero(self) -> bool:
        """Return True if this is the zero polynomial."""
        return not self._terms

    def is_constant(self) -> bool:
        """Return True if the degree is 0 or less, which includes the zero polynomial."""
        return self.degree <= 0

    def __bool__(self):
        return bool(self._terms)

    # ---------------- Comparison ----------------

    def __eq__(self, other):
        """Equal to a polynomial with the same ring and coefficients (and the same
        variable, unless constant), or, if constant, to that ring element."""
        if isinstance(other, Poly):
            return (self._ring == other._ring
                    and self._terms == other._terms
                    and (self.is_constant() or self._var == other._var))
        if self._ring.is_element(other):
            return self.is_constant() and self[0] == other
        return NotImplemented

    def __hash__(self):
        if self.is_constant():
            return hash(self[0])  # Must agree with equality to ring elements
        return hash((self._var, frozenset(self._terms.items())))

    def same_function(self, other) -> bool:
        """True if self(r) == other(r) for every r in a finite ring."""
        self._check_ring(other)
        if self._ring.elements is None:
            raise ValueError(f"{self._ring!r} is not finite")
        return all(self(r) == other(r) for r in self._ring.elements)

    # ---------------- Arithmetic ----------------

    def _check_ring(self, other):
        if self._ring != other._ring:
            raise ValueError(f"The polynomials are over different rings: "
                             f"{self._ring!r} and {other._ring!r}")

    def _result_var(self, other):
        """The variable of a sum or product.  A constant takes the other's variable."""
        if self._var == other._var or other.is_constant():
            return self._var
        if self.is_constant():
            return other._var
        raise ValueError(f"The variables differ: {self._var!r} and {other._var!r}")

    def _operand(self, value):
        """value as a polynomial that can be combined with self, or NotImplemented."""
        if isinstance(value, Poly):
            self._check_ring(value)
            return value
        try:
            return self._new({0: self._ring.coerce(value)})
        except TypeError:
            return NotImplemented

    def __pos__(self):
        return self

    def __neg__(self):
        return self._new({d: -c for d, c in self._terms.items()})

    def __add__(self, other):
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        var = self._result_var(other)
        terms = dict(self._terms)
        for d, c in other._terms.items():
            terms[d] = terms[d] + c if d in terms else c
        return self._new(terms, var)

    __radd__ = __add__  # Addition in a ring is commutative

    def __sub__(self, other):
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        return self + (-other)

    def __rsub__(self, other):
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        return other + (-self)

    def _times(self, other):
        """The product self * other of two polynomials, keeping the order of factors."""
        var = self._result_var(other)
        terms = {}
        for i, a in self._terms.items():
            for j, b in other._terms.items():
                product = a * b
                terms[i + j] = terms[i + j] + product if i + j in terms else product
        return self._new(terms, var)

    def _int_multiple(self, n):
        return self._new({d: self._ring.int_multiple(n, c) for d, c in self._terms.items()})

    def __mul__(self, other):
        if isinstance(other, Integral):
            return self._int_multiple(int(other))
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        return self._times(other)

    def __rmul__(self, other):
        if isinstance(other, Integral):
            return self._int_multiple(int(other))
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        return other._times(self)  # The scalar stays on the left

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        if n < 0:
            raise ValueError("A polynomial cannot be raised to a negative power")
        if n == 0:
            if self._ring.one is None:
                raise ValueError(f"{self._ring!r} has no multiplicative identity, "
                                 f"so p**0 is not defined")
            return self._new({0: self._ring.one})
        result, base, n = None, self, int(n)
        while n:  # Square and multiply; valid because the ring is associative
            if n & 1:
                result = base if result is None else result._times(base)
            n >>= 1
            if n:
                base = base._times(base)
        return result

    # ---------------- Division ----------------

    def divmod(self, divisor, side: str = "right"):
        """The quotient and remainder (q, r) of dividing by divisor, which is a
        polynomial or a ring element: deg r < deg divisor, and, for side="right"
        (the default), self == q * divisor + r.  For side="left" the divisor
        stands on the left of the quotient: self == divisor * q + r.  The two agree
        over a commutative ring.

        The leading coefficient of the divisor must be a unit of the ring, which
        makes the quotient and remainder unique; otherwise a ValueError is raised.
        Dividing by zero raises ZeroDivisionError.  Over floating-point numbers the
        identity holds only up to rounding, but the degree of the remainder is
        always smaller than that of the divisor.
        """
        if side not in ("left", "right"):
            raise ValueError(f"side must be 'left' or 'right', not {side!r}")
        divisor = self._operand(divisor)
        if divisor is NotImplemented:
            raise TypeError(f"Cannot divide a polynomial by {type(divisor).__name__}")
        return self._divide(divisor, side)

    def _divide(self, divisor, side):
        ring = self._ring
        var = self._result_var(divisor)
        if divisor.is_zero():
            raise ZeroDivisionError("polynomial division by zero")
        lead = divisor.leading_coefficient
        inverse = ring.inverse(lead)
        if inverse is None:
            raise ValueError(f"Cannot divide: the leading coefficient {ring.format(lead)} of "
                             f"the divisor is not a unit of {ring!r}")
        m = divisor.degree
        divisor_terms = [(j, b) for j, b in divisor._terms.items() if j != m]
        quotient, remainder = {}, dict(self._terms)
        while remainder and max(remainder) >= m:
            n = max(remainder)
            a = remainder.pop(n)        # The leading term goes away exactly, even if a
            c = a * inverse if side == "right" else inverse * a      # float rounds
            k = n - m
            quotient[k] = c
            for j, b in divisor_terms:  # Subtract (c x**k) * divisor, or divisor * (c x**k)
                t = c * b if side == "right" else b * c
                degree = j + k
                value = remainder[degree] - t if degree in remainder else -t
                if ring.is_zero(value):
                    remainder.pop(degree, None)
                else:
                    remainder[degree] = value
        return self._new(quotient, var), self._new(remainder, var)

    def __divmod__(self, other):
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        return self._divide(other, "right")

    def __rdivmod__(self, other):
        other = self._operand(other)
        if other is NotImplemented:
            return NotImplemented
        return other._divide(self, "right")

    def __floordiv__(self, other):
        result = self.__divmod__(other)
        return result if result is NotImplemented else result[0]

    def __rfloordiv__(self, other):
        result = self.__rdivmod__(other)
        return result if result is NotImplemented else result[0]

    def __mod__(self, other):
        result = self.__divmod__(other)
        return result if result is NotImplemented else result[1]

    def __rmod__(self, other):
        result = self.__rdivmod__(other)
        return result if result is NotImplemented else result[1]

    # ---------------- Calculus and roots ----------------

    def derivative(self, n: int = 1):
        """The formal n-th derivative with respect to the variable, the sum of
        ``i*a_i*x**(i-1)`` for n = 1.  It needs no division, so it exists over every ring,
        and it obeys the product rule ``(p*q)' = p'*q + p*q'``, because the variable
        commutes with the coefficients.  Over a ring in which the integer i is
        zero, a power of the variable can have the derivative zero."""
        if not isinstance(n, Integral) or n < 0:
            raise ValueError(f"The order of the derivative must be a non-negative integer, "
                             f"not {n!r}")
        n = int(n)
        terms = {}
        for degree, a in self._terms.items():
            if degree >= n:
                factor = 1                        # degree * (degree - 1) * ... * (degree - n + 1)
                for i in range(degree, degree - n, -1):
                    factor *= i
                terms[degree - n] = self._ring.int_multiple(factor, a)
        return self._new(terms)

    @classmethod
    def from_roots(cls, roots, ring: CoefficientRing = None, var: str = "x"):
        """The polynomial (x - r1)*(x - r2)*...*(x - rn), multiplied in this order.

        With no roots it is 1.  The ring must have a multiplicative identity; if
        it is omitted it is inferred from the roots.  Over a commutative ring
        every ri is a root of the result.  Over a noncommutative ring the order
        matters, and only the last root rn is certain to be one (in the sense that
        p.evaluate(rn) is zero, the evaluation that puts rn to the right of the
        coefficients), because evaluation does not respect products there.
        """
        roots = list(roots)
        ring = infer_ring(roots) if ring is None else ring
        result = cls({0: 1}, ring=ring, var=var) if ring.one is not None else None
        if result is None:
            raise ValueError(f"{ring!r} has no multiplicative identity, so (x - r) is not "
                             f"a polynomial over it")
        x = cls.variable(ring, var)
        for r in roots:
            result = result * (x - ring.coerce(r))
        return result

    # ---------------- Evaluation ----------------

    def evaluate(self, x, coefficients: str = "left"):
        """Substitute x, a ring element or a polynomial, for the variable.

        With coefficients="left" (the default) the result is sum(a_i * x**i), and
        with coefficients="right" it is sum(x**i * a_i).  The two agree if x
        commutes with the coefficients.  Over a noncommutative ring,
        (p * q)(r) need not equal p(r) * q(r).

        Substituting a polynomial gives the composition of the two polynomials.
        """
        if coefficients not in ("left", "right"):
            raise ValueError(f"coefficients must be 'left' or 'right', not {coefficients!r}")
        if isinstance(x, Poly):
            self._check_ring(x)
            result = x._new({})
            constant = x._new
        else:
            x = self._ring.coerce(x)
            result = self._ring.zero

            def constant(terms):
                return terms.get(0, self._ring.zero)

        # Horner's method, which never needs x**0 or a multiplicative identity
        for degree in range(self.degree, -1, -1):
            result = result * x if coefficients == "left" else x * result
            if degree in self._terms:
                result = result + constant({0: self._terms[degree]})
        return result

    def __call__(self, x):
        return self.evaluate(x)

    # ---------------- Divisors, roots, irreducibility ----------------

    def monic(self):
        """The polynomial divided by its leading coefficient, which must be a unit
        (commutative rings only)."""
        from finalg.poly.polyalg import monic
        return monic(self)

    def powmod(self, n: int, modulus):
        """self ** n reduced modulo the polynomial modulus, by repeated squaring."""
        from finalg.poly.polyalg import powmod
        return powmod(self, n, modulus)

    def gcd(self, other):
        """The greatest common divisor: monic over a field (QQ, QI, a finite field), with
        a positive leading coefficient over ZZ.  See finalg.poly.polyalg."""
        from finalg.poly.polyalg import gcd
        return gcd(self, other)

    def xgcd(self, other):
        """(g, s, t) with s*self + t*other == g == self.gcd(other), over a field."""
        from finalg.poly.polyalg import xgcd
        return xgcd(self, other)

    def lcm(self, other):
        """The monic least common multiple, over a field."""
        from finalg.poly.polyalg import lcm
        return lcm(self, other)

    def roots(self, multiplicities: bool = False):
        """The distinct roots in the ring as a list, or as a dict {root: multiplicity}.
        Exact, over finite rings, ZZ and QQ.  See finalg.poly.polyalg."""
        from finalg.poly.polyalg import roots
        return roots(self, multiplicities)

    def numeric_roots(self):
        """Approximate roots, with multiplicity, of a numeric polynomial, as a NumPy array."""
        from finalg.poly.polyalg import numeric_roots
        return numeric_roots(self)

    def is_irreducible(self) -> bool:
        """True if irreducible, over a finite field, ZZ, QQ or QI.  See finalg.poly.polyalg."""
        from finalg.poly.polyalg import is_irreducible
        return is_irreducible(self)

    def quotient_ring(self, max_order: int = 256, generator: str = "a"):
        """The finalg Ring (a Field if the polynomial is irreducible over a field) of the
        residues modulo this polynomial, R[x]/(f), for a finite commutative ring R.
        See finalg.poly.quotient."""
        from finalg.poly.quotient import quotient_ring
        return quotient_ring(self, max_order, generator)

    # ---------------- NumPy and SymPy ----------------

    def to_numpy(self, kind: str = "polynomial", dtype=None):
        """A NumPy version: a numpy.polynomial.Polynomial (kind="polynomial", the
        default), a numpy.poly1d (kind="poly1d") or the ndarray of coefficients in
        ascending order (kind="array").  Only numeric rings convert (ZZ, QQ, RR, ZI,
        QI), to float64 or complex128 unless dtype says otherwise; dtype=object keeps
        exact values.  See finalg.poly.convert."""
        from finalg.poly.convert import to_numpy
        return to_numpy(self, kind, dtype)

    @classmethod
    def from_numpy(cls, obj, ring: CoefficientRing = None, var: str = None,
                   max_denominator: int = None):
        """A Poly from a numpy.polynomial.Polynomial, numpy.poly1d, or an array of
        coefficients in ascending order.  With ring=QQ or QI, floats convert exactly
        unless max_denominator limits the denominators.  See finalg.poly.convert."""
        from finalg.poly.convert import from_numpy
        return from_numpy(cls, obj, ring, var, max_denominator)

    def to_sympy(self, symbol=None):
        """A sympy.Poly over the matching SymPy domain: ZZ, QQ, RR, ZZ_I, QQ_I, or
        GF(p) for a finalg ring that is Z_p.  See finalg.poly.convert."""
        from finalg.poly.convert import to_sympy
        return to_sympy(self, symbol)

    @classmethod
    def from_sympy(cls, expression, ring: CoefficientRing = None, var: str = None,
                   max_denominator: int = None):
        """A Poly from a sympy.Poly or a SymPy expression in one symbol, over the ring
        that matches its domain unless ring is given.  max_denominator limits the
        denominators of floats converted to QQ or QI.  See finalg.poly.convert."""
        from finalg.poly.convert import from_sympy
        return from_sympy(cls, expression, ring, var, max_denominator)

    # ---------------- Representation ----------------

    def __str__(self):
        """Terms in ascending degree, with an explicit '*', e.g. -2 - 4*x + x^2.
        Poly(str(p), ring=p.ring, var=p.var) == p, and the var can be left out if
        it is one letter."""
        return format_terms(self.items(), self._ring, self._var)

    def latex(self) -> str:
        """LaTeX for the polynomial, without surrounding dollar signs."""
        return latex_terms(self.items(), self._ring, self._var)

    def _repr_latex_(self):
        return f"${self.latex()}$"  # Used by Jupyter to display a polynomial

    def __repr__(self):
        literal = self._ring.literal
        nonzero = len(self._terms)
        if self.degree + 1 > 2 * nonzero + 4:  # Mostly zeros, so use a dict
            body = "{" + ", ".join(f"{d}: {literal(c)}" for d, c in self.items()) + "}"
        else:
            body = "[" + ", ".join(literal(c) for c in self.coefficients()) + "]"
        args = [body]
        if self._ring != infer_ring(()):
            args.append(f"ring={self._ring!r}")
        if self._var != "x":
            args.append(f"var={self._var!r}")
        return f"Poly({', '.join(args)})"
