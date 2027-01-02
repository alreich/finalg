"""Coefficient rings for the hypercomplex numbers of the optional package hyprat,
https://github.com/alreich/hyper_rationals.

finalg does not depend on hyprat.  hyprat is imported only when one of these rings
is used, and a polynomial whose coefficients are Hy or Hu objects finds its ring
without importing anything that is not already imported.

HyRing(signs)
    The Hy numbers of one rank and one signature.  signs has one entry per
    doubling level, lowest level first, as in hyprat: (-1,) is the complex
    numbers over Q, (1,) the split-complex numbers, (-1, -1) the quaternions
    and (1, -1) a split-quaternion algebra.  Only ranks 1 and 2 are allowed,
    because a coefficient ring must be associative and the octonions and the
    higher Cayley-Dickson algebras are not.

HuRing, the instance HU
    The Hurwitz integers, as hyprat.Hu objects.

Text format: an element is written as hyprat writes it, always in parentheses,
(1+2i+3j+4k), so a polynomial reads (1+2i)*x + (3j)*x^2.  A plain integer or
fraction without parentheses is also accepted when parsing.  Rings that are not
signed join their terms with '+', so a negative coefficient is written (-1).
The names i, j and k, as far as the ring has them, cannot be the variable.

Coefficients are read by hyprat's Hy.parse and Hu.parse, so they may have decimals
and exponents ((1.5e-3+2e1j)).  White space is allowed only at the ends and around
+ and -, not inside a number (so not around / or in an exponent) and not between a
coefficient and its unit; this module checks that itself, so the error does not
depend on how forgiving the installed hyprat is.

This needs a hyprat whose Hy.parse(text, signs=...) reads the text at the rank given
by signs, so that the quaternion (j), as str writes it, is not taken for the complex
unit; older releases (0.2.0) lack that and are refused with an ImportError.
"""

import re
from fractions import Fraction
from numbers import Integral, Rational

from finalg.poly.rings import CoefficientRing, IntegerRing, RationalRing, register_inference

_RATIONAL = re.compile(r"\d+(?:/\d+)?")
_FRACTION = re.compile(r"(\d+)/(\d+)")


_CHECKED = []   # Holds the hyprat module once it is known to be new enough


def _hyprat():
    """The hyprat package, imported on first use."""
    try:
        import hyprat
    except ImportError as error:
        raise ImportError("Polynomials over hypercomplex numbers need the hyprat "
                          "package, https://github.com/alreich/hyper_rationals") from error
    if not _CHECKED or _CHECKED[0] is not hyprat:
        try:
            new_enough = hyprat.Hy.parse("(j)", signs=(-1, -1)).rank == 2
        except (ValueError, TypeError):
            new_enough = False
        if not new_enough:
            raise ImportError("This hyprat is too old for polynomials over hypercomplex "
                              "numbers: Hy.parse(text, signs=...) must read the text at the "
                              "rank of signs.  Install the current "
                              "https://github.com/alreich/hyper_rationals")
        _CHECKED[:] = [hyprat]
    return hyprat


def _unit_names(rank: int) -> frozenset:
    return frozenset({1: ("j",), 2: ("i", "j", "k")}[rank])


def _normalize(text: str) -> str:
    """The text of one element with the allowed white space removed.

    White space may be at the ends and around + and -, nowhere else: not inside a
    number (so not around / or inside an exponent, where closing the gap would turn
    '1e - 3' into 1e-3) and not between a coefficient and its unit, where closing it
    would turn '1 2j' into 12j.  Every sign must be followed by a number or a unit.
    Older hyprat versions silently repaired some of this, so it is checked here.
    """
    body = re.sub(r"(?<!\d[eE])\s*([+-])\s*", r"\1", text.strip())
    if not body or re.search(r"\s", body) or re.search(r"[+-]$", body) or re.search(r"[+-][+-]", body):
        raise ValueError(f"{text!r} is not a well-formed element: white space is only allowed at "
                         "the ends and around + and -, and every sign needs a number or unit "
                         "after it")
    return body


class _HyprationalRing(CoefficientRing):
    """What HyRing and HuRing have in common."""

    @property
    def is_commutative(self) -> bool:
        return False

    def format(self, a) -> str:
        return str(a)  # Always (...)

    def needs_parentheses(self, text: str) -> bool:
        return not (text.startswith("(") and text.endswith(")"))

    def scan(self, text: str, pos: int):
        match = _RATIONAL.match(text, pos)
        if match:
            try:
                yield self.coerce(Fraction(match.group())), match.end()
            except (ZeroDivisionError, TypeError, ValueError):
                return

    def parse(self, text: str):
        text = _normalize(text)
        try:
            return self._parse("(" + text + ")")
        except (ValueError, TypeError, ZeroDivisionError):
            raise ValueError(f"{text!r} is not an element of {self!r}") from None

    def _parse(self, text: str):
        raise NotImplementedError

    def latex(self, a) -> str:
        return self._hy(a).latex()

    def _hy(self, a):
        return a

    def latex_needs_parentheses(self, a) -> bool:
        return not self.latex(a).isdigit()

    def latex_times(self, a) -> str:
        return ""


class HyRing(_HyprationalRing):
    """The Hy numbers of the signature signs, of rank 1 or 2 (see the module)."""

    def __init__(self, signs):
        signs = tuple(Fraction(s) for s in signs)
        if len(signs) not in (1, 2) or any(s == 0 for s in signs):
            raise ValueError("signs must have one or two nonzero entries, one for each "
                             "doubling level (rank 1 or 2); higher ranks are not "
                             "associative, so they cannot be coefficient rings")
        self._signs = signs
        self._rank = len(signs)
        hy = _hyprat().Hy
        self._zero = hy.from_array([0] * 2 ** self._rank, signs=signs)
        self._one = hy.from_array([1] + [0] * (2 ** self._rank - 1), signs=signs)

    @property
    def signs(self) -> tuple:
        """The signature, one Fraction per doubling level, lowest level first."""
        return self._signs

    @property
    def rank(self) -> int:
        """The number of Cayley-Dickson doubling levels, 1 or 2."""
        return self._rank

    @property
    def zero(self):
        return self._zero

    @property
    def one(self):
        return self._one

    @property
    def is_commutative(self) -> bool:
        return self._rank == 1

    def is_element(self, value) -> bool:
        return (isinstance(value, _hyprat().Hy) and value.rank == self._rank
                and tuple(value.signs) == self._signs)

    def coerce(self, value):
        hyprat = _hyprat()
        if isinstance(value, hyprat.Hy):
            if self.is_element(value):
                return value
            raise ValueError(f"{value} has rank {value.rank} and signs "
                             f"{tuple(str(s) for s in value.signs)}, not those of {self!r}")
        if isinstance(value, hyprat.Hu):
            if self._signs == (-1, -1):
                return value.to_hy()
            raise ValueError(f"A Hurwitz integer is an element of {HyRing((-1, -1))!r} only")
        if isinstance(value, Integral):
            return self._one * int(value)
        if isinstance(value, Rational):
            return self._one * Fraction(value.numerator, value.denominator)
        raise TypeError(f"Cannot convert {type(value).__name__} to an element of {self!r}")

    def int_multiple(self, n: int, a):
        return a * n

    def inverse(self, a):
        # Hy raises ZeroDivisionError for the zero divisors, which have no inverse (a
        # nonzero element of a split algebra can be one).  "is_unit" in hyprat means a
        # basis unit, not an invertible element, so it is not used here.
        try:
            return self.coerce(a.inverse())
        except ZeroDivisionError:
            return None

    def reserves(self, symbol: str) -> bool:
        return symbol in _unit_names(self._rank)

    def _parse(self, text: str):
        # The number of signs is the rank, so the quaternion (j) is not read as the
        # complex unit, which is also written j.
        return _hyprat().Hy.parse(text, signs=self._signs)

    def contains(self, other) -> bool:
        if isinstance(other, (IntegerRing, RationalRing)):
            return True
        if isinstance(other, HuRing):
            return self._signs == (-1, -1)
        return self == other

    def __eq__(self, other):
        if isinstance(other, HyRing):
            return self._signs == other._signs
        return NotImplemented

    def __hash__(self):
        return hash((HyRing, self._signs))

    def __repr__(self):
        return f"HyRing(signs={tuple(str(s) if s.denominator != 1 else int(s) for s in self._signs)})"


class HuRing(_HyprationalRing):
    """The Hurwitz integers, as hyprat.Hu objects.  Their quaternion units are
    i, j and k.  An int is accepted wherever a coefficient is expected."""

    @property
    def zero(self):
        return _hyprat().Hu(0)

    @property
    def one(self):
        return _hyprat().Hu(1)

    def is_element(self, value) -> bool:
        return isinstance(value, _hyprat().Hu)

    def coerce(self, value):
        hyprat = _hyprat()
        if isinstance(value, hyprat.Hu):
            return value
        if isinstance(value, Integral):
            return hyprat.Hu(int(value))
        if isinstance(value, hyprat.Hy):
            return hyprat.Hu.from_hy(value)  # ValueError if it is not a Hurwitz integer
        if isinstance(value, Rational):
            if value.denominator == 1:
                return hyprat.Hu(int(value.numerator))
            raise ValueError(f"{value} is not a Hurwitz integer")
        raise TypeError(f"Cannot convert {type(value).__name__} to a Hurwitz integer")

    def int_multiple(self, n: int, a):
        return a * n

    def inverse(self, a):
        # The Hurwitz units are the 24 elements of norm 1, and their inverses are
        # their conjugates
        return a.conjugate() if a.is_unit() else None

    def reserves(self, symbol: str) -> bool:
        return symbol in _unit_names(2)

    def _parse(self, text: str):
        return _hyprat().Hu.parse(text)

    def _hy(self, a):
        return a.to_hy()

    def contains(self, other) -> bool:
        return isinstance(other, (HuRing, IntegerRing))

    def join(self, other):
        if isinstance(other, RationalRing) or (isinstance(other, HyRing)
                                               and other.signs == (-1, -1)):
            return HyRing((-1, -1))
        return None

    def __eq__(self, other):
        if isinstance(other, HuRing):
            return True
        return NotImplemented

    def __hash__(self):
        return hash(HuRing)

    def __repr__(self):
        return "HU"


HU = HuRing()


@register_inference
def _infer_hyprat(value):
    if type(value).__module__.split(".")[0] != "hyprat":
        return None
    hyprat = _hyprat()
    if isinstance(value, hyprat.Hu):
        return HU
    if isinstance(value, hyprat.Hy):
        return HyRing(value.signs)
    return None
