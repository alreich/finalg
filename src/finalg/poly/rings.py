"""Coefficient rings for polynomials.

Arithmetic dunder methods are enough to add and multiply coefficients, but they
do not say what zero and one are, how to turn user input into a coefficient, or
how to write a coefficient down.  A CoefficientRing supplies those things.

This module does not depend on the rest of finalg.
"""

import re
from abc import ABC, abstractmethod
from numbers import Integral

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
        if re.fullmatch(r"[+-]?\d+", text.strip()):
            return int(text)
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
