"""Coefficient rings for the Gaussian integers (Zi) and Gaussian rationals (Qi)
of the optional package gint, https://github.com/alreich/gaussian-integers.

finalg does not depend on gint.  gint is imported only when one of these rings is
used, and a polynomial whose coefficients are Zi or Qi objects finds its ring
without importing anything that is not already imported.

Text format: an element prints as gint prints it, (1+2j) or (1/2+3/4j), with the
unit symbol that gint is set to use.  The element 3j is written (3j) in a
polynomial, a real element without parentheses, and a negative real in
parentheses, as in (-3)*x.  The unit symbol cannot be the name of the variable.
"""

import re
from fractions import Fraction
from numbers import Integral, Rational

from finalg.poly.rings import CoefficientRing, IntegerRing, RationalRing, register_inference, tidy

_RATIONAL = re.compile(r"\d+(?:/\d+)?")
_INTEGER = re.compile(r"\d+")
_FRACTION = re.compile(r"(\d+)/(\d+)")


def _gint():
    """The gint package, imported on first use."""
    try:
        import gint
    except ImportError as error:
        raise ImportError("Polynomials over Gaussian integers need the gint package, "
                          "https://github.com/alreich/gaussian-integers") from error
    if not hasattr(gint, "Zi"):
        raise ImportError("The installed package named gint is not the Gaussian-integer "
                          "package https://github.com/alreich/gaussian-integers (the name "
                          "is shared with an unrelated package on PyPI)")
    return gint


class _GaussianRing(CoefficientRing):
    """What the Gaussian integers and the Gaussian rationals have in common."""

    @property
    def zero(self):
        return _gint().Zi(0)

    @property
    def one(self):
        return _gint().Zi(1)

    @property
    def is_commutative(self) -> bool:
        return True

    def int_multiple(self, n: int, a):
        return a * n

    def inverse(self, a):
        # gint gives the inverse of a Gaussian integer as a Zi exactly when it is a unit
        try:
            result = a.inverse()
        except ZeroDivisionError:
            return None
        return result if self.is_element(result) else None

    def reserves(self, symbol: str) -> bool:
        return symbol == _gint().Zi.get_unit_symbol()

    def format(self, a) -> str:
        return str(a)

    def needs_parentheses(self, text: str) -> bool:
        # (1+2j) already has them, and 3 needs none, but 3j, -3 and 1/2 do
        return not (text.isdigit() or (text.startswith("(") and text.endswith(")")))

    def _construct(self, text: str):
        """Zi(text) or Qi(text), as the ring requires."""
        raise NotImplementedError

    def parse(self, text: str):
        compact = tidy(text)
        try:
            return self._construct(compact)
        except (ValueError, TypeError, ZeroDivisionError):
            raise ValueError(f"{text!r} is not an element of {self!r}") from None

    def latex(self, a) -> str:
        text = self.format(a)
        if text.startswith("("):
            text = text[1:-1]
        return _FRACTION.sub(r"\\frac{\1}{\2}", text)

    def latex_needs_parentheses(self, a) -> bool:
        text = self.format(a)
        return not (text.isdigit() or _RATIONAL.fullmatch(text))

    def latex_times(self, a) -> str:
        return ""

    def __eq__(self, other):
        if type(other) is type(self):
            return True
        return NotImplemented

    def __hash__(self):
        return hash(type(self))


class ZiRing(_GaussianRing):
    """The Gaussian integers, as gint.Zi objects.

    An int is accepted wherever a coefficient is expected.
    """

    def is_element(self, value) -> bool:
        return isinstance(value, _gint().Zi)

    def coerce(self, value):
        gint = _gint()
        if isinstance(value, gint.Zi):
            return value
        if isinstance(value, gint.Qi):  # A Qi that is a Gaussian integer is a Zi already
            raise ValueError(f"{value} is not a Gaussian integer")
        if isinstance(value, Integral):
            return gint.Zi(int(value))
        raise TypeError(f"Cannot convert {type(value).__name__} to a Gaussian integer")

    def scan(self, text: str, pos: int):
        match = _INTEGER.match(text, pos)
        if match:
            yield _gint().Zi(int(match.group())), match.end()

    def _construct(self, text: str):
        return _gint().Zi(text)

    def contains(self, other) -> bool:
        return isinstance(other, (ZiRing, IntegerRing))

    def join(self, other):
        return QI if isinstance(other, RationalRing) else None

    def __repr__(self):
        return "ZI"


class QiRing(_GaussianRing):
    """The Gaussian rationals, as gint.Qi objects.

    gint turns a Qi whose parts are integers into a Zi, so the elements of this
    ring are both Zi and Qi objects.  An int, a Fraction or a Zi is accepted
    wherever a coefficient is expected.
    """

    is_field = True

    def is_element(self, value) -> bool:
        gint = _gint()
        return isinstance(value, (gint.Zi, gint.Qi))

    def coerce(self, value):
        gint = _gint()
        if isinstance(value, (gint.Zi, gint.Qi)):
            return value
        if isinstance(value, Integral):
            return gint.Zi(int(value))
        if isinstance(value, Rational):
            return gint.Qi(Fraction(value.numerator, value.denominator), 0)
        raise TypeError(f"Cannot convert {type(value).__name__} to a Gaussian rational")

    def format(self, a) -> str:
        return str(a.real) if a.imag == 0 else str(a)  # 1/2, not (1/2+0j)

    def scan(self, text: str, pos: int):
        match = _RATIONAL.match(text, pos)
        if match:
            try:
                yield self.coerce(Fraction(match.group())), match.end()
            except ZeroDivisionError:
                return

    def _construct(self, text: str):
        return _gint().Qi(text)

    def contains(self, other) -> bool:
        return isinstance(other, (ZiRing, QiRing, RationalRing, IntegerRing))

    def __repr__(self):
        return "QI"


ZI = ZiRing()
QI = QiRing()


@register_inference
def _infer_gint(value):
    if type(value).__module__.split(".")[0] != "gint":
        return None
    gint = _gint()
    if isinstance(value, gint.Qi):
        return QI
    if isinstance(value, gint.Zi):
        return ZI
    return None
