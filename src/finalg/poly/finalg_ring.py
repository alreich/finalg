"""The adapter that lets finalg Rings and Fields supply polynomial coefficients."""

from numbers import Integral

from finalg.element import Element
from finalg.poly.rings import CoefficientRing, register_inference
from finalg.ring import Ring


class FinalgRing(CoefficientRing):
    """Coefficients taken from a finalg Ring or Field.

    Coefficients are stored as finalg Elements.  Wherever a coefficient is
    expected, you may give an Element, the element's name (a str), or an int.
    Note the difference between the last two: the str '1' is the element named
    '1', while the int 1 is the ring's multiplicative identity, whatever its name.
    """

    def __init__(self, algebra: Ring):
        if not isinstance(algebra, Ring):
            raise TypeError(f"Expected a finalg Ring or Field, not {type(algebra).__name__}")
        self._algebra = algebra
        self._elements = algebra.element_map()  # name -> Element
        self._zero = self._elements[algebra.zero]
        self._one = None if algebra.one is None else self._elements[algebra.one]
        self._commutative = algebra.mult_is_commutative()

    @property
    def algebra(self) -> Ring:
        """The underlying finalg Ring or Field."""
        return self._algebra

    @property
    def zero(self) -> Element:
        return self._zero

    @property
    def one(self):
        return self._one

    @property
    def is_commutative(self) -> bool:
        return self._commutative

    @property
    def elements(self) -> tuple:
        return tuple(self._elements.values())

    def is_element(self, value) -> bool:
        return isinstance(value, Element) and value.algebra == self._algebra

    def coerce(self, value) -> Element:
        if isinstance(value, Element):
            if value.algebra != self._algebra:
                raise ValueError(f"{value} is an element of {value.algebra.name}, "
                                 f"not of {self._algebra.name}")
            return self._elements[value.name]
        if isinstance(value, str):
            if value not in self._elements:
                raise ValueError(f"{value!r} is not an element of {self._algebra.name}")
            return self._elements[value]
        if isinstance(value, Integral):
            if value == 0:
                return self._zero
            if self._one is None:
                raise ValueError(f"{self._algebra.name} has no multiplicative identity, "
                                 f"so {value} does not name an element of it")
            return self.int_multiple(int(value), self._one)
        raise TypeError(f"Cannot convert {type(value).__name__} to an element of "
                        f"{self._algebra.name}")

    def int_multiple(self, n: int, a: Element) -> Element:
        # The order of every element of the additive group divides the ring's order
        return super().int_multiple(n % self._algebra.order, a)

    def literal(self, a: Element) -> str:
        return repr(a.name)

    def reserves(self, symbol: str) -> bool:
        return symbol in self._elements

    def __eq__(self, other):
        if isinstance(other, FinalgRing):
            return self._algebra == other._algebra
        return NotImplemented

    def __hash__(self):
        return hash(self._algebra)

    def __repr__(self):
        return f"FinalgRing(<{self._algebra.name}>)"


@register_inference
def _infer_finalg_ring(value):
    if isinstance(value, Element) and isinstance(value.algebra, Ring):
        return FinalgRing(value.algebra)
    return None
