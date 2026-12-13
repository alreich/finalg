"""Quotient rings R[x]/(f) of polynomials over a finite ring R, as finalg algebras, and
the finite fields GF(p**n) that they give.

The elements of R[x]/(f) are the residues of polynomials modulo f, that is, the
polynomials of degree below that of f.  They are named by the text of the polynomial
with its spaces removed, such as 0, 1, a, 1+a, 2*a or 1+2*a+a^2, with coefficients
written as the elements of R are named.  The variable is written "a", the class of x,
rather than "x", so that polynomials over the new ring can use x as their variable
(a ring does not allow its own element names as variables).  The generator argument
changes that letter.
"""

from itertools import product

from finalg.poly.polynomial import Poly


def _name(p) -> str:
    return str(p).replace(" ", "")


def quotient_ring(f, max_order: int = 256, generator: str = "a"):
    """The finalg algebra R[x]/(f) for a polynomial f over a finite, commutative ring R
    that has an identity (a FinalgRing).

    f must have degree at least 1 and a leading coefficient that is a unit of R (it is
    divided by it, which does not change the ideal).  The result has len(R)**deg(f)
    elements, and is a Field if R is a field and f is irreducible, and a Ring otherwise
    (a ring with zero divisors, as when f has roots or R has zero divisors).  Making
    the operation tables takes time that grows with the square of the order, so a
    quotient of more than max_order elements is refused unless you raise max_order (the
    default, 256, takes about 20 seconds).  The elements are named after their polynomials
    in the variable generator (see the module documentation).
    """
    from finalg import make_finite_algebra
    if not isinstance(generator, str) or not generator.isidentifier():
        raise ValueError(f"The generator must be a variable name, not {generator!r}")
    ring = f.ring
    if ring.elements is None:
        raise ValueError(f"Quotient rings are made from finite rings, and {ring!r} is not")
    if not ring.is_commutative or ring.one is None:
        raise ValueError(f"The coefficient ring must be commutative with an identity, "
                         f"and {ring!r} is not")
    n = f.degree
    if n < 1:
        raise ValueError("The modulus must have degree at least 1")
    f = f.monic()
    if ring.reserves(generator):
        raise ValueError(f"{generator!r} is the name of an element of {ring!r}; choose another generator")
    elements = ring.elements
    order = len(elements) ** n
    if order > max_order:
        raise ValueError(f"The quotient would have {order} elements, more than max_order="
                         f"{max_order}; raise max_order if you want it")
    # The first coefficient changes fastest, so 0, 1, ... (the constants) come first
    var = f.var
    f = f._new(dict(f.items()), generator)       # the residues are polynomials in the generator
    residues = [Poly(dict(enumerate(reversed(digits))), ring=ring, var=generator)
                for digits in product(elements, repeat=n)]
    names = [_name(p) for p in residues]
    if len(set(names)) != order:
        raise ValueError("The elements of the coefficient ring do not have names that "
                         "make the residues distinguishable")
    index = {name: i for i, name in enumerate(names)}
    addition = [[index[_name(a + b)] for b in residues] for a in residues]
    multiplication = [[index[_name((a * b) % f)] for b in residues] for a in residues]
    base = ring.algebra.name
    shown = str(f._new(dict(f.items()), var))
    return make_finite_algebra(f"{base}[{var}]/({shown})".replace(" ", ""),
                               f"The residues of polynomials over {base} modulo {shown}",
                               names, addition, multiplication)


def find_irreducible(ring, n: int):
    """The first monic irreducible polynomial of degree n over a finite field (a
    FinalgRing), searching the polynomials in the order of their coefficients with the
    constant term changing fastest.  It is not a Conway polynomial."""
    if n < 1:
        raise ValueError("The degree must be at least 1")
    if not ring.is_field:
        raise ValueError(f"{ring!r} is not a finite field")
    for digits in product(ring.elements, repeat=n):
        candidate = Poly(dict(enumerate(reversed(digits))) | {n: ring.one}, ring=ring)
        if candidate.is_irreducible():
            return candidate
    raise AssertionError("Every finite field has irreducible polynomials of every degree")


def galois_field(p: int, n: int = 1, max_order: int = 256):
    """The finite field with p**n elements (p prime) as a finalg Field.

    For n = 1 it is the integers mod p.  Otherwise it is GF(p)[x]/(f) for the first
    monic irreducible polynomial f of degree n that find_irreducible gives, so its
    elements are named like 0, 1, 2, x, 1+x, ... ; different choices of f give
    isomorphic fields.
    """
    from finalg import generate_algebra_mod_n
    from finalg.poly.finalg_ring import FinalgRing
    if not isinstance(p, int) or not isinstance(n, int) or p < 2 or n < 1:
        raise ValueError("p must be a prime and n a positive integer")
    if any(p % d == 0 for d in range(2, int(p ** 0.5) + 1)):
        raise ValueError(f"{p} is not prime")
    prime_field = generate_algebra_mod_n(p)
    if n == 1:
        return prime_field
    ring = FinalgRing(prime_field)
    return quotient_ring(find_irreducible(ring, n), max_order)
