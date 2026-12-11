"""Writing polynomials as text and parsing them.

The plain-text format, for example

    -2 - 4*x + x^2           integers
    a1 + x + a3*x^2          2x2 matrices over Z2 (a9 is the identity matrix)
    {0} + {1}*x              the powerset ring on {0, 1}

follows these rules:

* Terms are written in ascending degree, each as coefficient*variable^degree,
  with an explicit '*'.
* A coefficient is left out only if it is the ring's multiplicative identity,
  and only next to the variable.  The constant term is always written.
* A coefficient whose text is compound, like 1:2, is put in parentheses.
* A minus sign is used only by rings whose elements have signs (the integers).
  Elsewhere terms are joined with '+'.

The parser accepts what the formatter writes (give var if its name is longer than
one letter), and a little more: any white space
between tokens, '**' for '^', a leading '+', and several terms of the same degree,
which are added.  It finds the coefficients by matching the ring's element names
and brackets, so names that contain spaces or operators, like {0, 1}, are fine.
It never splits the text at spaces.

This module does not depend on the rest of finalg.
"""

import re

_IDENTIFIER = re.compile(r"[^\W\d]\w*")
_DIGITS = re.compile(r"\d+")


# ---------------- Output ----------------

def _term_text(c, degree, ring, var):
    """The text of the term c*var^degree, where c is not written with a sign."""
    if degree == 0:
        power = ""
    elif degree == 1:
        power = var
    else:
        power = f"{var}^{degree}"
    if degree > 0 and ring.one is not None and c == ring.one:
        return power
    text = ring.format(c)
    if ring.needs_parentheses(text):
        text = f"({text})"
    return text if degree == 0 else f"{text}*{power}"


def format_terms(items, ring, var) -> str:
    """The plain text of the polynomial with these (degree, coefficient) pairs,
    which must be nonzero and in ascending order of degree."""
    if not items:
        return ring.format(ring.zero)
    result = ""
    for k, (degree, c) in enumerate(items):
        negative = ring.is_signed and ring.is_negative(c)
        text = _term_text(-c if negative else c, degree, ring, var)
        if k == 0:
            result = ("-" if negative else "") + text
        else:
            result += (" - " if negative else " + ") + text
    return result


def _latex_var(var: str) -> str:
    if len(var) == 1:
        return var
    return r"\mathit{" + var.replace("_", r"\_") + "}"


def _latex_term(c, degree, ring, var) -> str:
    power = "" if degree == 0 else _latex_var(var) + ("" if degree == 1 else f"^{{{degree}}}")
    if degree > 0 and ring.one is not None and c == ring.one:
        return power
    text = ring.latex(c)
    if ring.needs_parentheses(ring.format(c)):
        text = f"({text})"
    if degree == 0:
        return text
    # Digits can sit next to the variable (4x); anything else gets an explicit dot
    return text + power if text.isdigit() else text + r"\cdot " + power


def latex_terms(items, ring, var) -> str:
    """The LaTeX (without surrounding dollar signs) of the polynomial with these
    (degree, coefficient) pairs, in the same order and with the same signs as
    format_terms."""
    if not items:
        return ring.latex(ring.zero)
    result = ""
    for k, (degree, c) in enumerate(items):
        negative = ring.is_signed and ring.is_negative(c)
        text = _latex_term(-c if negative else c, degree, ring, var)
        if k == 0:
            result = ("-" if negative else "") + text
        else:
            result += (" - " if negative else " + ") + text
    return result


# ---------------- Input ----------------

class _Parser:
    def __init__(self, text, ring, var):
        self.text = text
        self.ring = ring
        self.var = var  # None until it is known
        self.pos = 0
        self.n = len(text)

    def error(self, message, pos=None):
        pos = self.pos if pos is None else pos
        raise ValueError(f"Cannot parse {self.text!r}: {message} (at position {pos})")

    def skip_space(self, pos):
        while pos < self.n and self.text[pos].isspace():
            pos += 1
        return pos

    def parse(self):
        self.pos = self.skip_space(0)
        if self.pos == self.n:
            self.error("the text is empty")
        terms = {}
        sign = self.sign(first=True)
        while True:
            degree, c = self.term()
            if sign < 0:
                c = -c
            terms[degree] = terms[degree] + c if degree in terms else c
            self.pos = self.skip_space(self.pos)
            if self.pos == self.n:
                return terms, self.var
            sign = self.sign(first=False)

    def sign(self, first):
        """Consume a '+' or '-' and return 1 or -1.  A first term needs no sign."""
        ch = self.text[self.pos]
        if ch == "+" or ch == "-":
            if ch == "-" and not self.ring.is_signed:
                self.error(f"{self.ring!r} has no minus sign; join the terms with '+'")
            self.pos = self.skip_space(self.pos + 1)
            if self.pos == self.n:
                self.error(f"expected a term after '{ch}'")
            return -1 if ch == "-" else 1
        if first:
            return 1
        self.error("expected '+' or '-' between terms")

    def coefficients(self):
        """Yield (element, end) for each way a coefficient can start at self.pos."""
        yield from self.ring.scan(self.text, self.pos)
        if self.text[self.pos] == "(":
            depth = 0
            for i in range(self.pos, self.n):
                if self.text[i] == "(":
                    depth += 1
                elif self.text[i] == ")":
                    depth -= 1
                    if depth == 0:
                        try:
                            yield self.ring.parse(self.text[self.pos + 1:i].strip()), i + 1
                        except (ValueError, TypeError):
                            pass
                        break

    def power(self, pos):
        """Match var or var^n at pos and return (degree, end), or None if there is
        no variable there."""
        match = _IDENTIFIER.match(self.text, pos)
        if not match:
            return None
        name = match.group()
        if self.var is None:
            # Only a single letter is taken as a variable.  Anything longer is more
            # likely a mistyped element name, so it needs an explicit var.
            if len(name) != 1 or self.ring.reserves(name):
                return None
            self.var = name
        elif name != self.var:
            return None
        end = self.skip_space(match.end())
        for op in ("^", "**"):
            if self.text.startswith(op, end):
                start = self.skip_space(end + len(op))
                digits = _DIGITS.match(self.text, start)
                if not digits:
                    self.error(f"expected a degree after '{op}'", start)
                return int(digits.group()), digits.end()
        return 1, match.end()

    def term(self):
        """Parse a term at self.pos; return (degree, coefficient) and move past it."""
        first = None
        after_star = None  # Where a variable was expected after a '*'
        for c, end in self.coefficients():
            first = first or (c, end)
            after = self.skip_space(end)
            if after == self.n or self.text[after] in "+-":
                self.pos = end
                return 0, c  # A constant term
            if self.text[after] == "*":
                start = self.skip_space(after + 1)
                saved = self.var
                found = self.power(start)
                if found is not None:
                    degree, self.pos = found
                    return degree, c
                self.var = saved
                after_star = after_star or start
        found = self.power(self.pos)
        if found is not None:
            if self.ring.one is None:
                self.error(f"{self.ring!r} has no multiplicative identity, so the variable "
                           f"needs a coefficient, as in coefficient*{self.var}")
            degree, self.pos = found
            return degree, self.ring.one
        if after_star is not None:
            wanted = self.var if self.var is not None else "a one-letter variable"
            more = " (use the var argument for a longer name)" if self.var is None else ""
            self.error(f"expected {wanted} after '*'{more}", after_star)
        if first is not None:
            end = first[1]
            hint = ""
            if _IDENTIFIER.match(self.text, self.skip_space(end)):
                hint = " (write the coefficient and the variable with an explicit '*')"
            self.error(f"expected '+', '-' or '*' after the coefficient "
                       f"{self.text[self.pos:end]!r}{hint}", end)
        if self.var is None:
            self.error(f"expected a coefficient of {self.ring!r} or a one-letter variable "
                       f"(use the var argument for a longer name)")
        self.error(f"expected a coefficient of {self.ring!r} or {self.var}")


def parse_terms(text, ring, var=None):
    """Parse a polynomial.  Return ({degree: coefficient}, var), where var is the
    variable that the text uses, or None if the text has none.

    If var is given the text may use no other variable name; if it is None the
    name is taken from the text, which must then use a one-letter name.  Raises
    ValueError if the text is not a polynomial over ring."""
    return _Parser(text, ring, var).parse()
