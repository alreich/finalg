"""Coefficient rings for polynomials.

Arithmetic dunder methods are enough to add and multiply coefficients, but they
do not say what zero and one are, how to turn user input into a coefficient, or
how to write a coefficient down.  A CoefficientRing supplies those things.

This module does not depend on the rest of finalg.
"""

import re
from abc import ABC, abstractmethod
from fractions import Fraction
from numbers import Integral, Rational, Real

_CLOSERS = {"(": ")", "[": "]", "{": "}"}


def _is_atom(text: str) -> bool:
    """True if text can stand next to '*' without parentheses: a run of word
    characters and dots (like 3, a1 or 2.5), or text that is enclosed, from its
    first character to its last, by one pair of matching brackets (like {0, 1})."""
    if re.fullmatch(r"[\w.]+", text):
        return True
    if not text or text[0] not in _CLOSERS:
        return False
    stack = []
    for i, ch in enumerate(text):
        if ch in _CLOSERS:
            stack.append(_CLOSERS[ch])
        elif ch in _CLOSERS.values():
            if not stack or stack.pop() != ch:
                return False
            if not stack:
                return i == len(text) - 1
    return False


def tidy(text: str) -> str:
    """text without the white space at its ends or around '+', '-' and '/', so
    that ( 1 + 2j ) can be read as (1+2j).  Other white space is kept, because it
    separates things (1 2 is not 12)."""
    return re.sub(r"\s*([+\-/])\s*", r"\1", text.strip())


_LATEX_ESCAPES = {"{": r"\{", "}": r"\}", "_": r"\_", "#": r"\#", "%": r"\%", "&": r"\&",
                  "$": r"\$", "~": r"\sim ", "\\": r"\backslash ", " ": r"\ ", "^": r"\wedge "}


class CoefficientRing(ABC):
    """An associative ring that supplies the coefficients of polynomials.

    Elements of the ring must support +, binary -, unary -, * and == with each
    other.  Multiplication need not be commutative, and there need not be a
    multiplicative identity.
    """

    @property
    @abstractmethod
    def zero(self):
        """The additive identity."""

    @property
    @abstractmethod
    def one(self):
        """The multiplicative identity, or None if the ring does not have one."""

    @property
    @abstractmethod
    def is_commutative(self) -> bool:
        """True if multiplication is commutative."""

    @property
    def elements(self):
        """A tuple of all of the elements, if the ring is finite; otherwise None."""
        return None

    @property
    def is_exact(self) -> bool:
        """False if arithmetic rounds (floating point), so that algorithms which need
        exact zero tests, such as the Euclidean algorithm, are not meaningful."""
        return True

    @property
    def is_field(self) -> bool:
        """True if the ring is a commutative ring with 1 != 0 in which every nonzero
        element has an inverse.  The default decides it for a finite ring and says
        False for any other, so an infinite ring that is a field must override this."""
        if "_is_field" not in self.__dict__:
            elements = self.elements
            self.__dict__["_is_field"] = (
                elements is not None and self.one is not None and self.is_commutative
                and not self.is_zero(self.one)
                and all(self.is_zero(a) or self.is_unit(a) for a in elements))
        return self.__dict__["_is_field"]

    @abstractmethod
    def is_element(self, value) -> bool:
        """True if value is an element of this ring, without any conversion."""

    @abstractmethod
    def coerce(self, value):
        """Convert value to an element of this ring.

        An integer n means n times the multiplicative identity.  Raises TypeError
        if values of this type cannot be converted, and ValueError if this
        particular value cannot be.
        """

    def is_zero(self, a) -> bool:
        """True if the ring element a is the additive identity."""
        return a == self.zero

    def int_multiple(self, n: int, a):
        """Return a + a + ... + a (n terms), for any integer n and ring element a.

        This is defined even if the ring has no multiplicative identity.
        """
        if n < 0:
            n, a = -n, -a
        result = self.zero
        while n:
            if n & 1:
                result = result + a
            n >>= 1
            if n:
                a = a + a
        return result

    def inverse(self, a):
        """The two-sided multiplicative inverse of the element a, or None if a has
        none (so a is not a unit).  Used to divide polynomials, which needs the leading
        coefficient of the divisor to be a unit.

        The default searches a finite ring; the ring of numbers and the like override
        it.  A ring that is not finite and does not override it raises
        NotImplementedError."""
        if self.one is None:
            return None
        elements = self.elements
        if elements is None:
            raise NotImplementedError(f"{self!r} does not say which of its elements have "
                                      f"inverses, so polynomials over it cannot be divided")
        cache = self.__dict__.setdefault("_inverse_cache", {})
        key = self.format(a)
        if key not in cache:
            one = self.one
            cache[key] = next((b for b in elements if a * b == one and b * a == one), None)
        return cache[key]

    def is_unit(self, a) -> bool:
        """True if the element a has a two-sided multiplicative inverse."""
        return self.inverse(a) is not None

    def literal(self, a) -> str:
        """Python source for the element a, in a form that coerce() accepts."""
        return repr(a)

    def reserves(self, symbol: str) -> bool:
        """True if symbol already means something in this ring, so that it cannot
        be used as the name of a polynomial's variable."""
        return False

    def contains(self, other: "CoefficientRing") -> bool:
        """True if every element of the ring other is also an element of this ring,
        so that coefficients from both can be mixed in one polynomial.  Used to
        infer the ring of a list of coefficients, e.g. Gaussian integers together
        with Gaussian rationals."""
        return self == other

    def join(self, other: "CoefficientRing"):
        """A ring that contains both this ring and other, or None if this ring does
        not know of one.  Used to infer the ring of mixed coefficients, e.g. the
        Gaussian integers together with fractions."""
        return None

    # ---------------- Text ----------------
    #
    # The defaults below suit a finite ring whose elements print as their names.
    # A ring of numbers overrides the signed and parsing methods.

    @property
    def is_signed(self) -> bool:
        """True if a minus sign means something in this ring's notation, so that
        a polynomial is written 1 - x rather than 1 + (-x).  Rings whose elements
        are names (a1, {0}, ...) are not signed."""
        return False

    def is_negative(self, a) -> bool:
        """True if a is written with a minus sign.  Only used if is_signed."""
        return False

    def format(self, a) -> str:
        """The text of the element a, without parentheses.  For a signed ring, the
        text of a negative element is the text of -a with a minus sign in front."""
        return str(a)

    def needs_parentheses(self, text: str) -> bool:
        """True if the coefficient text (as returned by format) must be put in
        parentheses when it is written in a polynomial, e.g. 3 or {0, 1} do not
        and 1:2 or 1+2j do."""
        return not _is_atom(text)

    def _names(self) -> dict:
        """A dict {format(a): a} for a finite ring, cached; None if infinite."""
        table = self.__dict__.get("_name_table", False)
        if table is False:
            elements = self.elements
            table = None if elements is None else {self.format(e): e for e in elements}
            self.__dict__["_name_table"] = table
        return table

    def scan(self, text: str, pos: int):
        """Yield (element, end) for each way the text of an element can start at
        text[pos], longest first.  Parentheses are handled by the caller.

        The default recognizes the formatted elements of a finite ring."""
        table = self._names()
        if table is None:
            return
        for name in sorted(table, key=len, reverse=True):
            if name and text.startswith(name, pos):
                yield table[name], pos + len(name)

    def parse(self, text: str):
        """The element whose text is text, which has no surrounding parentheses.
        Raises ValueError if there is none."""
        table = self._names()
        if table is not None:
            if text in table:
                return table[text]
            raise ValueError(f"{text!r} is not an element of {self!r}")
        try:
            return self.coerce(text)
        except TypeError as error:
            raise ValueError(str(error)) from None

    def latex(self, a) -> str:
        """LaTeX for the element a, without parentheses."""
        text = self.format(a)
        if text.isdigit():
            return text
        return r"\mathrm{" + "".join(_LATEX_ESCAPES.get(ch, ch) for ch in text) + "}"

    def latex_needs_parentheses(self, a) -> bool:
        """True if latex(a) must be put in parentheses next to the variable."""
        return self.needs_parentheses(self.format(a))

    def latex_times(self, a) -> str:
        """What goes between latex(a) and the variable: nothing for a number, as
        in 4x, and otherwise an explicit dot."""
        return "" if self.latex(a).isdigit() else r"\cdot "


class IntegerRing(CoefficientRing):
    """The ring of integers, using Python's int."""

    @property
    def zero(self) -> int:
        return 0

    @property
    def one(self) -> int:
        return 1

    @property
    def is_commutative(self) -> bool:
        return True

    def is_element(self, value) -> bool:
        return isinstance(value, Integral)

    def coerce(self, value) -> int:
        if isinstance(value, Integral):
            return int(value)
        raise TypeError(f"Not an integer: {value!r}")

    def int_multiple(self, n: int, a: int) -> int:
        return n * a

    def inverse(self, a: int):
        return a if a in (1, -1) else None      # The units are 1 and -1, each its own inverse

    @property
    def is_signed(self) -> bool:
        return True

    def is_negative(self, a: int) -> bool:
        return a < 0

    def format(self, a: int) -> str:
        return str(int(a))

    def scan(self, text: str, pos: int):
        match = re.compile(r"\d+").match(text, pos)
        if match:
            yield int(match.group()), match.end()

    def parse(self, text: str) -> int:
        compact = tidy(text)
        if re.fullmatch(r"[+-]?\d+", compact):
            return int(compact)
        raise ValueError(f"{text!r} is not an integer")

    def latex(self, a: int) -> str:
        return str(int(a))

    def __eq__(self, other):
        if isinstance(other, IntegerRing):
            return True
        return NotImplemented

    def __hash__(self):
        return hash(IntegerRing)

    def __repr__(self):
        return "ZZ"


ZZ = IntegerRing()


class RationalRing(CoefficientRing):
    """The field of rational numbers, using fractions.Fraction.

    An int is accepted wherever a coefficient is expected.  A float is not,
    because turning it into a fraction would expose its binary rounding; convert
    it yourself with Fraction(x).limit_denominator() or Fraction(x) if you mean it.
    """

    is_field = True

    @property
    def zero(self) -> Fraction:
        return Fraction(0)

    @property
    def one(self) -> Fraction:
        return Fraction(1)

    @property
    def is_commutative(self) -> bool:
        return True

    def is_element(self, value) -> bool:
        return isinstance(value, Fraction)

    def coerce(self, value) -> Fraction:
        if isinstance(value, Fraction):
            return value
        if isinstance(value, Rational):  # int and other exact rational types
            return Fraction(value.numerator, value.denominator)
        if isinstance(value, float):
            raise TypeError(f"Not a rational number: {value!r} (convert a float with "
                            f"Fraction(x) first)")
        raise TypeError(f"Not a rational number: {value!r}")

    def int_multiple(self, n: int, a: Fraction) -> Fraction:
        return n * a

    def inverse(self, a: Fraction):
        return None if a == 0 else 1 / a

    @property
    def is_signed(self) -> bool:
        return True

    def is_negative(self, a: Fraction) -> bool:
        return a < 0

    def format(self, a: Fraction) -> str:
        return str(a)

    def scan(self, text: str, pos: int):
        match = _RATIONAL.match(text, pos)
        if match:
            yield self.parse(match.group()), match.end()

    def parse(self, text: str) -> Fraction:
        compact = tidy(text)
        if _RATIONAL_SIGNED.fullmatch(compact):
            try:
                return Fraction(compact)
            except ZeroDivisionError:
                raise ValueError(f"{text!r} has a zero denominator") from None
        raise ValueError(f"{text!r} is not a rational number")

    def latex(self, a: Fraction) -> str:
        sign = "-" if a < 0 else ""
        a = abs(a)
        return sign + (str(a.numerator) if a.denominator == 1 else
                       f"\\frac{{{a.numerator}}}{{{a.denominator}}}")

    def latex_needs_parentheses(self, a: Fraction) -> bool:
        return False

    def latex_times(self, a: Fraction) -> str:
        return ""

    def contains(self, other) -> bool:
        return isinstance(other, (RationalRing, IntegerRing))

    def __eq__(self, other):
        if isinstance(other, RationalRing):
            return True
        return NotImplemented

    def __hash__(self):
        return hash(RationalRing)

    def __repr__(self):
        return "QQ"


QQ = RationalRing()


class FloatRing(CoefficientRing):
    """Floating-point numbers, using Python's float.

    This is not exactly a ring, because floating-point arithmetic rounds: the
    ring axioms and p == q * d + r hold only up to rounding error, and equality
    of polynomials compares coefficients exactly.  An int is accepted wherever a
    coefficient is expected.  Not-a-number and infinity are not accepted.
    """

    is_field = True
    is_exact = False

    @property
    def zero(self) -> float:
        return 0.0

    @property
    def one(self) -> float:
        return 1.0

    @property
    def is_commutative(self) -> bool:
        return True

    def is_element(self, value) -> bool:
        return isinstance(value, float)

    def coerce(self, value) -> float:
        exact = isinstance(value, Integral)
        if exact or (isinstance(value, Real) and not isinstance(value, Rational)):
            try:
                result = float(value)
            except OverflowError:
                raise ValueError(f"{value!r} is too large for a float") from None
            if result != result or result in (float("inf"), float("-inf")):
                raise ValueError(f"{value!r} is not a finite number")
            return result
        raise TypeError(f"Not a float: {value!r}" + (
            " (convert a Fraction with float(x) first)" if isinstance(value, Rational) else ""))

    def int_multiple(self, n: int, a: float) -> float:
        return n * a

    def inverse(self, a: float):
        if a == 0:
            return None
        result = 1.0 / a
        return result if result - result == 0 else None      # Not infinity: a is tiny

    @property
    def is_signed(self) -> bool:
        return True

    def is_negative(self, a: float) -> bool:
        return a < 0

    def format(self, a: float) -> str:
        return repr(float(a))  # The shortest text that reads back as the same float

    def scan(self, text: str, pos: int):
        match = _FLOAT.match(text, pos)
        if match:
            yield float(match.group()), match.end()

    def parse(self, text: str) -> float:
        compact = tidy(text)
        if _FLOAT_SIGNED.fullmatch(compact):
            result = float(compact)
            if result - result == 0:  # False for infinity (and nan)
                return result
        raise ValueError(f"{text!r} is not a finite decimal number")

    def needs_parentheses(self, text: str) -> bool:
        return False  # 1.5 and 1e-05 are written as they are; a sign is not part of text

    def latex(self, a: float) -> str:
        text = repr(float(a))
        mantissa, e, exponent = text.partition("e")
        return mantissa if not e else f"{mantissa}\\times 10^{{{int(exponent)}}}"

    def latex_times(self, a: float) -> str:
        return ""

    def latex_needs_parentheses(self, a: float) -> bool:
        return False

    def __eq__(self, other):
        if isinstance(other, FloatRing):
            return True
        return NotImplemented

    def __hash__(self):
        return hash(FloatRing)

    def __repr__(self):
        return "RR"


RR = FloatRing()

_RATIONAL = re.compile(r"\d+(?:/\d+)?")
_RATIONAL_SIGNED = re.compile(r"[+-]?\d+(?:/\d+)?")
_FLOAT_BODY = r"(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?"
_FLOAT = re.compile(_FLOAT_BODY)
_FLOAT_SIGNED = re.compile(r"[+-]?" + _FLOAT_BODY)

# Functions that take a value and return its ring, or None if they don't recognize it.
_inferences = []


def register_inference(function):
    """Register a function that maps a coefficient to its CoefficientRing, or to
    None if it does not recognize the coefficient's type."""
    _inferences.append(function)
    return function


@register_inference
def _infer_builtin(value):
    if isinstance(value, Fraction):
        return QQ
    if isinstance(value, float):
        return RR
    return None


def infer_ring(values) -> CoefficientRing:
    """Return the ring that the coefficients in values belong to.

    Integers fit into every ring, so any other recognized element decides the
    ring.  If there are only integers (or nothing), the ring is ZZ.  If the
    coefficients come from several rings, one of them must contain all the
    others (see CoefficientRing.contains), as the Gaussian rationals contain the
    Gaussian integers; otherwise a TypeError is raised.
    """
    rings = []
    for value in values:
        if isinstance(value, Integral):
            continue
        for inference in _inferences:
            ring = inference(value)
            if ring is not None:
                if ring not in rings:
                    rings.append(ring)
                break
        else:
            raise TypeError(f"Cannot infer a ring from {value!r}; use the ring argument")
    if not rings:
        return ZZ
    while True:
        for ring in rings:
            if all(ring.contains(other) for other in rings):
                return ring
        for a in rings:  # No ring contains the others, so look for a bigger one
            for b in rings:
                joined = None if a is b else a.join(b) or b.join(a)
                if joined is not None:
                    rings = [r for r in rings if r is not a and r is not b] + [joined]
                    break
            else:
                continue
            break
        else:
            raise TypeError("The coefficients belong to different rings: "
                            + ", ".join(repr(ring) for ring in rings))
