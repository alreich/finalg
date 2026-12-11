"""Coefficient rings for polynomials.

Arithmetic dunder methods are enough to add and multiply coefficients, but they
do not say what zero and one are, how to turn user input into a coefficient, or
how to write a coefficient down.  A CoefficientRing supplies those things.

This module does not depend on the rest of finalg.
"""

from abc import ABC, abstractmethod
from numbers import Integral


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

    def literal(self, a) -> str:
        """Python source for the element a, in a form that coerce() accepts."""
        return repr(a)

    def reserves(self, symbol: str) -> bool:
        """True if symbol already means something in this ring, so that it cannot
        be used as the name of a polynomial's variable."""
        return False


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

    def __eq__(self, other):
        if isinstance(other, IntegerRing):
            return True
        return NotImplemented

    def __hash__(self):
        return hash(IntegerRing)

    def __repr__(self):
        return "ZZ"


ZZ = IntegerRing()

# Functions that take a value and return its ring, or None if they don't recognize it.
_inferences = []


def register_inference(function):
    """Register a function that maps a coefficient to its CoefficientRing, or to
    None if it does not recognize the coefficient's type."""
    _inferences.append(function)
    return function


def infer_ring(values) -> CoefficientRing:
    """Return the ring that the coefficients in values belong to.

    Integers fit into every ring, so any other recognized element decides the
    ring.  If there are only integers (or nothing), the ring is ZZ.
    """
    unrecognized = []
    for value in values:
        if isinstance(value, Integral):
            continue
        for inference in _inferences:
            ring = inference(value)
            if ring is not None:
                return ring
        unrecognized.append(value)
    if unrecognized:
        raise TypeError(f"Cannot infer a ring from {unrecognized[0]!r}; use the ring argument")
    return ZZ
