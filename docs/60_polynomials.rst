Polynomials
===========

``finalg.poly`` provides univariate **polynomials over a ring** ``R``,
where the ring can be an ordinary number system (integers, rationals,
floats), **any finite ring or field made with finalg**, or, if the
optional packages are installed, the Gaussian integers, quaternions and
other hypercomplex numbers. (Conversion to and from NumPy and SymPy, and
the optional packages, are described in the next chapter.)

The ideas behind it:

-  A polynomial is a **formal** object, stored as a sparse mapping
   ``{degree: nonzero coefficient}``. Two polynomials are equal if their
   coefficients are, even if, over a finite ring, they define the same
   *function*. (``same_function`` tests that.)
-  ``x`` **commutes** with the coefficients, but the coefficients need
   not commute with each other. So polynomials over matrices or
   quaternions work, and ``c*p`` and ``p*c`` can differ.
-  Each polynomial knows its **coefficient ring**, which supplies zero,
   one, inverses, parsing and formatting. Polynomials are immutable and
   hashable.

Everything here is imported from ``finalg.poly``; ``Poly`` is also
available as ``finalg.Poly``.

.. code:: ipython3

    import finalg as fg
    from finalg import generate_algebra_mod_n
    from finalg.poly import Poly, ZZ, QQ, RR, FinalgRing
    
    p = Poly([-2, -4, 1])          # integer coefficients, lowest degree first
    print(p)
    print(p * p)


.. parsed-literal::

    Finite Algebras:
      To see a listing of built-in example algebras, run finalg.examples.about()
      To retrieve an example algebra, use finalg.examples[INDEX]
    
    -2 - 4*x + x^2
    4 + 16*x + 12*x^2 - 8*x^3 + x^4


.. code:: ipython3

    # The same thing over a finalg ring: the integers mod 4
    Z4 = FinalgRing(generate_algebra_mod_n(4))
    q = Poly([1, 2, 3], ring=Z4)
    print(q, "   ", q * q)


.. parsed-literal::

    1 + 2*x + 3*x^2     1 + 2*x^2 + x^4


Making Polynomials
------------------

A polynomial can be made from a list of coefficients (lowest degree
first), from a ``{degree: coefficient}`` dictionary, or from text in the
same format that ``str`` writes. The variable is ``x``, unless you say
otherwise with ``var=``.

.. code:: ipython3

    print(Poly([1, 2, 3]))                       # a list: 1 + 2x + 3x^2
    print(Poly({0: 1, 5: 2}))                    # a dict, convenient for sparse polynomials
    print(Poly("-2 - 4*x + x^2"))                # text
    print(Poly([1, 2, 3], var="t"))              # another variable name
    print(Poly.parse("1 + 2*s", var="s").var)    # text can supply the variable itself


.. parsed-literal::

    1 + 2*x + 3*x^2
    1 + 2*x^5
    -2 - 4*x + x^2
    1 + 2*t + 3*t^2
    s


.. code:: ipython3

    print(Poly.variable())              # x
    print(Poly.monomial(3, 4))          # 3x^4
    x = Poly.variable()
    print((x - 1) * (x + 1) * (x ** 2 + 1))


.. parsed-literal::

    x
    3*x^4
    -1 + x^4


A polynomial reports its ``degree`` (the zero polynomial has degree -1),
its ``leading_coefficient``, and each coefficient by indexing. ``repr``
shows what you would type to get it back.

.. code:: ipython3

    p = Poly([5, 0, 0, 7])
    print(p.degree, p.leading_coefficient, p[3], p[1], p[10])
    print(p.coefficients(), p.items())
    print(repr(p), repr(Poly({0: 1, 50: 2})), Poly([]).degree)


.. parsed-literal::

    3 7 7 0 0
    [5, 0, 0, 7] [(0, 5), (3, 7)]
    Poly([5, 0, 0, 7]) Poly({0: 1, 50: 2}) -1


If you do not give a ``ring``, it is inferred from the coefficients:
ints give ``ZZ``, ``Fraction``\ s give ``QQ``, floats give ``RR``, and
finalg elements give a ``FinalgRing``.

.. code:: ipython3

    from fractions import Fraction
    print(repr(Poly([Fraction(1, 2), 1])), repr(Poly([0.5, 1])), repr(Poly([1, 2])))


.. parsed-literal::

    Poly([Fraction(1, 2), Fraction(1, 1)], ring=QQ) Poly([0.5, 1.0], ring=RR) Poly([1, 2])


Coefficient Rings
-----------------

-  **``ZZ``**: Python ``int``.
-  **``QQ``**: ``fractions.Fraction``.
-  **``RR``**: ``float``. Arithmetic rounds, so the ring axioms hold
   only approximately.
-  **``FinalgRing(R)``**: the elements of any finalg ``Ring`` or
   ``Field``: finite, possibly with zero divisors, noncommutative, or
   without an identity.
-  **``ZI``, ``QI``**: ``gint.Zi`` and ``gint.Qi`` (optional package
   ``gint``).
-  **``HyRing(signs)``, ``HU``**: ``hyprat.Hy`` and ``hyprat.Hu``
   (optional package ``hyprat``).

Coefficients of a ``FinalgRing`` may be given as elements, as element
**names** (strings), or as ints. An int ``n`` means *n times the
multiplicative identity*, which is not necessarily the element named
``'n'``.

.. code:: ipython3

    Z4 = FinalgRing(generate_algebra_mod_n(4))
    print(Poly(['1', '2'], ring=Z4))             # the elements named '1' and '2'
    print(Poly([1, 2, 5], ring=Z4))              # ints: 5 * 1 = 1 in Z4
    print(Poly([1, 2], ring=Z4)[1], type(Poly([1, 2], ring=Z4)[1]).__name__)


.. parsed-literal::

    1 + 2*x
    1 + 2*x + x^2
    2 Element


Any finalg ring will do. Here are polynomials over the ring of all 2×2
matrices with entries in Z2 (a **noncommutative** ring with 16
elements), and over a **powerset ring**, where addition is symmetric
difference and multiplication is intersection.

.. code:: ipython3

    M, names, _ = fg.generate_nxn_matrix_algebra(generate_algebra_mod_n(2))
    MR = FinalgRing(M)                       # the ring of 2x2 matrices over Z2
    print(MR.is_commutative, len(MR.elements), "identity:", MR.one)
    print(names[MR.one.name])
    print(Poly([MR.coerce('a6'), 1], ring=MR))      # a6 + x, where a6 is the matrix [[0,1],[1,0]]
    
    PR = FinalgRing(fg.generate_powerset_ring(2))
    print(PR.elements)
    print(Poly([PR.elements[1], PR.elements[2]], ring=PR))


.. parsed-literal::

    False 16 identity: a9
    [['1' '0']
     ['0' '1']]
    a6 + x
    ({}, {0}, {1}, {0, 1})
    {0} + {1}*x


A ring need not have an identity. The even residues mod 8 (the ring
:math:`2\mathbb{Z}/8\mathbb{Z}`) have none, so there is no way to write
``x`` itself, and an int other than 0 does not name an element.

.. code:: ipython3

    values = [0, 2, 4, 6]
    add = [[values.index((a + b) % 8) for b in values] for a in values]
    mult = [[values.index((a * b) % 8) for b in values] for a in values]
    EVEN = FinalgRing(fg.make_finite_algebra("2Z8", "Even residues mod 8", [str(v) for v in values], add, mult))
    print(EVEN.one)
    p = Poly(['2', '4', '6'], ring=EVEN)
    print(p, "   ", p * p)
    try:
        Poly.variable(EVEN)
    except ValueError as e:
        print("ValueError:", e)


.. parsed-literal::

    None
    2 + 4*x + 6*x^2     4 + 4*x^4
    ValueError: FinalgRing(<2Z8>) has no multiplicative identity, so 'x' by itself is not a polynomial over it


Arithmetic
----------

``+``, ``-``, ``*`` and ``**`` work as you would expect, with scalars
allowed on either side. An **int times a polynomial** is repeated
addition, which makes sense even in a ring without an identity.

.. code:: ipython3

    x = Poly.variable()
    p, q = x ** 2 + 3 * x + 2, x + 1
    print(p + q, "|", p - q, "|", p * q, "|", q ** 3)
    print(2 * p, "|", p * 2, "|", p + 10, "|", 1 - q)


.. parsed-literal::

    3 + 4*x + x^2 | 1 + 2*x + x^2 | 2 + 5*x + 4*x^2 + x^3 | 1 + 3*x + 3*x^2 + x^3
    4 + 6*x + 2*x^2 | 4 + 6*x + 2*x^2 | 12 + 3*x + x^2 | -x


**Zero divisors** make the degree of a product drop, and can even make a
product of nonzero polynomials zero. In :math:`\mathbb{Z}_4[x]`:

.. code:: ipython3

    a = Poly([2, 2], ring=Z4)            # 2 + 2x
    print(a * a)                         # (2 + 2x)^2 = 4 + 8x + 4x^2 = 0
    print(Poly([1, 2], ring=Z4) ** 2)    # 1 + 4x + 4x^2 = 1: a unit of degree 1


.. parsed-literal::

    0
    1


Over a **noncommutative** ring the order of the factors matters, and so
does the side a scalar stands on:

.. code:: ipython3

    X, Y = MR.coerce('a6'), MR.coerce('a7')
    print("X*Y == Y*X ?", X * Y == Y * X)
    p = Poly([X, 1], ring=MR)                  # X + x
    print("p*Y:", p * Y)
    print("Y*p:", Y * p)
    print("(X + x)(Y + x):", Poly([X, 1], ring=MR) * Poly([Y, 1], ring=MR))
    print("(Y + x)(X + x):", Poly([Y, 1], ring=MR) * Poly([X, 1], ring=MR))


.. parsed-literal::

    X*Y == Y*X ? False
    p*Y: a13 + a7*x
    Y*p: a11 + a7*x
    (X + x)(Y + x): a13 + a1*x + x^2
    (Y + x)(X + x): a11 + a1*x + x^2


Polynomial arithmetic always satisfies the ring axioms (up to rounding,
for floats), which the test suite checks over many rings. Here is a
quick spot check over the matrix ring:

.. code:: ipython3

    import random
    rng = random.Random(1)
    def rand(): return Poly([rng.choice(MR.elements) for _ in range(rng.randint(0, 4))], ring=MR)
    ok = True
    for _ in range(200):
        a, b, c = rand(), rand(), rand()
        ok &= (a * b) * c == a * (b * c) and a * (b + c) == a * b + a * c and (a + b) * c == a * c + b * c
    print("associative and distributive on 200 random triples:", ok)


.. parsed-literal::

    associative and distributive on 200 random triples: True


Evaluation and Composition
--------------------------

``p(r)`` evaluates :math:`\sum a_i r^i` (coefficients on the **left**).
Over a noncommutative ring, ``p.evaluate(r, coefficients="right")``
gives :math:`\sum r^i a_i` instead. Calling a polynomial with a
polynomial composes them.

.. code:: ipython3

    p = Poly([1, 2, 3])                # 1 + 2x + 3x^2
    print(p(2), "|", p(Poly([0, 1, 1])), "|", p(Poly([0, 1]) ** 2))


.. parsed-literal::

    17 | 1 + 2*x + 5*x^2 + 6*x^3 + 3*x^4 | 1 + 2*x^2 + 3*x^4


.. code:: ipython3

    p = Poly([X, Y, 1], ring=MR)       # X + Y x + x^2
    print(p.evaluate(X, coefficients="left"), p.evaluate(X, coefficients="right"))


.. parsed-literal::

    a4 a2


Over a noncommutative ring, :math:`(pq)(r)` need not equal
:math:`p(r)\,q(r)`, so evaluation is *not* a ring homomorphism there.

A matrix can be substituted into a polynomial whose coefficients are
matrices. As a check, the **Cayley–Hamilton theorem** says that a matrix
satisfies its own characteristic polynomial,
:math:`x^2 - (\operatorname{tr}A)\,x + \det A`. Over Z2 that is
:math:`x^2 + (a+d)x + (ad+bc)`, and we can verify it for every one of
the 16 matrices:

.. code:: ipython3

    def char_poly(A):
        a, b, c, d = (int(A[i, j]) for i in (0, 1) for j in (0, 1))
        return Poly([(a * d + b * c) % 2, (a + d) % 2, 1], ring=MR)   # ints mean multiples of the identity matrix
    
    print(all(char_poly(names[n])(MR.coerce(n)) == MR.zero for n in names), "(all 16 matrices)")
    print(char_poly(names['a7']))


.. parsed-literal::

    True (all 16 matrices)
    a9 + x + x^2


Over a finite ring, two different polynomials can define the **same
function**. Equality compares coefficients; ``same_function`` compares
values:

.. code:: ipython3

    Z2 = FinalgRing(generate_algebra_mod_n(2))
    a = Poly([0, 1, 1], ring=Z2)             # x + x^2
    print(a, "|", [a(t) for t in Z2.elements], "|", a == Poly([], ring=Z2), "|", a.same_function(Poly([], ring=Z2)))


.. parsed-literal::

    x + x^2 | [0, 0] | False | True


Text and Display
----------------

``str(p)`` writes terms in ascending degree with an explicit ``*``, and
parentheses around compound coefficients. The text is read back by
``Poly(text, ring=...)``, so the two form a round trip. ``p.latex()``
gives LaTeX, and in a Jupyter notebook a bare ``p`` displays as typeset
math.

.. code:: ipython3

    p = Poly([1, -3, 3, -1])
    print(str(p), "|", p.latex())
    print(Poly(str(p)) == p)
    q = Poly(['1', '2', '3'], ring=Z4)
    print(Poly(str(q), ring=Z4) == q, "|", q.latex())
    print(Poly([MR.coerce('a6'), 1], ring=MR))      # elements print as their names
    p                                               # in Jupyter, a bare polynomial is typeset


.. parsed-literal::

    1 - 3*x + 3*x^2 - x^3 | 1 - 3x + 3x^{2} - x^{3}
    True
    True | 1 + 2x + 3x^{2}
    a6 + x




.. math::

    1 - 3x + 3x^{2} - x^{3}



The variable cannot have the same name as an element of the ring (or the
text could not be read back), and it must be an identifier:

.. code:: ipython3

    for var in ['a6', '2']:
        try:
            Poly([1, 1], ring=MR, var=var)
        except ValueError as e:
            print("ValueError:", e)


.. parsed-literal::

    ValueError: 'a6' cannot be the variable, because it is already a symbol of FinalgRing(<F2_2x2>)
    ValueError: The variable name must be an identifier, not '2'


Division with Remainder
-----------------------

``divmod(p, d)``, ``p // d`` and ``p % d`` give the quotient ``q`` and
remainder ``r`` with

.. math:: p = q\,d + r,\qquad \deg r < \deg d,

which are unique when the **leading coefficient of ``d`` is a unit** of
the ring. Over a noncommutative ring, ``p.divmod(d, side="left")``
divides on the other side: :math:`p = d\,q + r`.

.. code:: ipython3

    p, d = Poly([-6, 1, 1, 1]), Poly([1, 1])     # x^3 + x^2 + x - 6  by  x + 1
    q, r = divmod(p, d)
    print(q, "|", r, "|", q * d + r == p)
    print(Poly([1, 2, 3]) // Poly([0, 1]), "|", Poly([1, 2, 3]) % Poly([0, 1]))


.. parsed-literal::

    1 + x^2 | -7 | True
    2 + 3*x | 1


Division over ``ZZ`` never produces floats. Dividing by ``2x + 1`` is
refused, because 2 is not a unit of the integers, but the same division
works over the rationals, where it is:

.. code:: ipython3

    try:
        Poly([1, 2, 3]) // Poly([1, 2])
    except ValueError as e:
        print("ValueError:", e)
    print(divmod(Poly([1, 2, 3], ring=QQ), Poly([1, 2], ring=QQ)))
    try:
        Poly([1, 2]) // 0
    except ZeroDivisionError as e:
        print("ZeroDivisionError:", e)


.. parsed-literal::

    ValueError: Cannot divide: the leading coefficient 2 of the divisor is not a unit of ZZ
    (Poly([Fraction(1, 4), Fraction(3, 2)], ring=QQ), Poly([Fraction(3, 4)], ring=QQ))
    ZeroDivisionError: polynomial division by zero


Over a ring with zero divisors, ``ring.inverse(a)`` and
``ring.is_unit(a)`` say what can be divided by. In :math:`\mathbb{Z}_6`
only 1 and 5 are units:

.. code:: ipython3

    Z6 = FinalgRing(generate_algebra_mod_n(6))
    print([(a.name, Z6.is_unit(a)) for a in Z6.elements])
    p = Poly([1, 2, 3, 4], ring=Z6)
    print(divmod(p, Poly([1, 5], ring=Z6)))          # 5 is a unit


.. parsed-literal::

    [('0', False), ('1', True), ('2', False), ('3', False), ('4', False), ('5', True)]
    (Poly(['3', '5', '2'], ring=FinalgRing(<R6>)), Poly(['4'], ring=FinalgRing(<R6>)))


Over the matrices the two sides give different answers:

.. code:: ipython3

    p = Poly([X, Y, 1, X], ring=MR)
    d = Poly([Y, X], ring=MR)                  # leading coefficient X is invertible here
    right, left = p.divmod(d), p.divmod(d, side="left")
    print("right:", right)
    print("left: ", left)
    print(right[0] * d + right[1] == p, d * left[0] + left[1] == p)


.. parsed-literal::

    right: (Poly(['a12', 'a13', 'a9'], ring=FinalgRing(<F2_2x2>)), Poly(['a14'], ring=FinalgRing(<F2_2x2>)))
    left:  (Poly(['a10', 'a11', 'a9'], ring=FinalgRing(<F2_2x2>)), Poly(['a14'], ring=FinalgRing(<F2_2x2>)))
    True True


Derivatives and Polynomials from Roots
--------------------------------------

``derivative(n)`` is the **formal** derivative
:math:`\sum i\,a_i x^{i-1}`, so it exists over every ring (it uses
integer multiples, not division), and it obeys the product rule over
commutative rings. Over a ring of characteristic :math:`p`, it can lose
terms: the derivative of :math:`x^p` is 0.

.. code:: ipython3

    p = Poly([1, 2, 3, 4])
    print(p.derivative(), "|", p.derivative(2), "|", p.derivative(4))
    F5 = FinalgRing(generate_algebra_mod_n(5))
    print(Poly({5: 1, 1: 1}, ring=F5).derivative())   # (x^5 + x)' = 5x^4 + 1 = 1 in characteristic 5
    a, b = Poly([1, 2, 0, 1]), Poly([3, 0, 5])
    print((a * b).derivative() == a.derivative() * b + a * b.derivative())


.. parsed-literal::

    2 + 6*x + 12*x^2 | 6 + 24*x | 0
    1
    True


``Poly.from_roots(roots)`` multiplies :math:`(x - r)` for each root, in
the order given. Over a noncommutative ring, only the *last* root is
guaranteed to be a root (evaluating with coefficients on the left).

.. code:: ipython3

    f = Poly.from_roots([1, 2, 3])
    print(f, "|", [f(r) for r in (1, 2, 3)])
    print(Poly.from_roots([Fraction(1, 2), Fraction(-1, 3)]))
    print(Poly.from_roots([1, 1], ring=Z4), "|", Poly.from_roots([]))


.. parsed-literal::

    -6 + 11*x - 6*x^2 + x^3 | [0, 0, 0]
    -(1/6) - (1/6)*x + x^2
    1 + 2*x + x^2 | 1


Greatest Common Divisors, Least Common Multiples, and Roots
-----------------------------------------------------------

``gcd`` works over ``ZZ`` and over **exact fields**: ``QQ``, and every
finite field. A gcd is **monic** over a field, and has a positive
leading coefficient over ``ZZ``, where the content (the gcd of the
coefficients) is part of the answer. ``xgcd`` gives Bézout’s identity,
and ``lcm`` the monic least common multiple.

.. code:: ipython3

    a, b = Poly([-1, 0, 1]), Poly([1, 2, 1])          # x^2 - 1 and (x + 1)^2
    print(a.gcd(b), "|", Poly([2, 4]).gcd(Poly([4, 8, 4])), "|", Poly([6, 0, 6]).gcd(Poly([-9, 0, 9])))
    aq, bq = Poly([-1, 0, 1], ring=QQ), Poly([1, 2, 1], ring=QQ)
    g, s, t = aq.xgcd(bq)
    print(g, "|", s, "|", t, "|", s * aq + t * bq == g)
    print(aq.lcm(bq))


.. parsed-literal::

    1 + x | 2 | 3
    1 + x | -(1/2) | (1/2) | True
    -1 - x + x^2 + x^3


Floating-point and non-field rings are refused, because the Euclidean
algorithm needs exact arithmetic and division by every nonzero element:

.. code:: ipython3

    for ring in (RR, Z4):
        try:
            Poly([1, 1], ring=ring).gcd(Poly([1], ring=ring))
        except TypeError as e:
            print("TypeError:", e)


.. parsed-literal::

    TypeError: gcd needs exact arithmetic, and RR rounds
    TypeError: gcd needs coefficients in a field, and FinalgRing(<R4>) is not one


``roots()`` gives the exact roots, as a list, or, with
``multiplicities=True``, as a dictionary. Over ``ZZ`` and ``QQ`` it uses
the rational root theorem; over a **finite ring** it tries every
element, so it also works with zero divisors:

.. code:: ipython3

    print(Poly([-6, 11, -6, 1]).roots(), "|", Poly([0, 0, -1, 0, 1]).roots(multiplicities=True))
    print(Poly([-1, 2], ring=QQ).roots(), "|", Poly([-1, 2]).roots(), "(no integer roots)")
    Z8 = FinalgRing(generate_algebra_mod_n(8))
    r = Poly([-1, 0, 1], ring=Z8).roots()           # x^2 = 1 has four solutions in Z8
    print([a.name for a in r], "-- more roots than the degree, because of zero divisors")
    print({k.name: m for k, m in Poly.from_roots([1, 1, 2], ring=F5).roots(multiplicities=True).items()})


.. parsed-literal::

    [1, 2, 3] | {-1: 1, 0: 2, 1: 1}
    [Fraction(1, 2)] | [] (no integer roots)
    ['1', '3', '5', '7'] -- more roots than the degree, because of zero divisors
    {'1': 2, '2': 1}


For approximate roots of numeric polynomials there is
``numeric_roots()``, which uses NumPy:

.. code:: ipython3

    print(Poly([-2.0, 0.0, 1.0]).numeric_roots())
    print(Poly([1, 0, 1]).numeric_roots())


.. parsed-literal::

    [-1.41421356  1.41421356]
    [0.-1.j 0.+1.j]


Irreducible Polynomials and Finite Fields
-----------------------------------------

``is_irreducible()`` is decided over every **finite field** (by Rabin’s
test), and over ``ZZ``, ``QQ`` and ``QI`` (the last three by SymPy). A
polynomial over ``ZZ`` with a common factor in its coefficients is not
irreducible, so ``2x + 2`` is not. Over a finite field there is a neat
check: the number of monic irreducible polynomials of degree :math:`n`
over :math:`\mathbb{F}_2` is 2, 1, 2, 3, 6, 9, … for
:math:`n = 1, 2, 3, ...`.

.. code:: ipython3

    import itertools
    F2 = FinalgRing(generate_algebra_mod_n(2))
    def monic(ring, n):
        for digits in itertools.product(ring.elements, repeat=n):
            yield Poly(dict(enumerate(reversed(digits))) | {n: ring.one}, ring=ring)
    print([sum(f.is_irreducible() for f in monic(F2, n)) for n in range(1, 7)])
    print(Poly([1, 1, 0, 1], ring=F2).is_irreducible(), Poly([1, 0, 1], ring=F2).is_irreducible())   # x^3+x+1 and x^2+1
    print(Poly([1, 0, 1]).is_irreducible(), Poly([2, 2]).is_irreducible(), Poly([-1, 0, 1], ring=QQ).is_irreducible())


.. parsed-literal::

    [2, 1, 2, 3, 6, 9]
    True False
    True False False


Quotient rings
~~~~~~~~~~~~~~

For a polynomial ``f`` over a finite commutative ring with identity,
``f.quotient_ring()`` makes the finalg algebra :math:`R[x]/(f)`. Its
elements are the residues, the polynomials of degree below that of
``f``, named by their text with the variable written as ``a`` (so that
``x`` is still free for polynomials *over* the new ring). It is a
``Field`` if :math:`R` is a field and ``f`` is irreducible, and a
``Ring`` otherwise:

.. code:: ipython3

    K = Poly([1, 1, 1], ring=F2).quotient_ring()       # F2[x]/(x^2 + x + 1)
    R = Poly([1, 0, 1], ring=F2).quotient_ring()       # F2[x]/(x^2 + 1) = F2[x]/((x + 1)^2)
    print(type(K).__name__, K.order, K.elements)
    print(type(R).__name__, R.order, R.elements)
    print("zero divisors of the ring:", R.zero_divisors())


.. parsed-literal::

    Field 4 ('0', '1', 'a', '1+a')
    Ring 4 ('0', '1', 'a', '1+a')
    zero divisors of the ring: ['1+a']


Finite fields: ``galois_field``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``galois_field(p, n)`` makes the field with :math:`p^n` elements, as a
finalg ``Field``, from the first monic irreducible polynomial of degree
``n`` over :math:`\mathbb{Z}_p` (which ``find_irreducible`` finds).
Building the operation tables takes time that grows quickly with the
order, so there is a default limit of 256 elements (``max_order``).

.. code:: ipython3

    from finalg.poly import galois_field, find_irreducible
    GF8 = galois_field(2, 3)
    print(find_irreducible(F2, 3), "|", type(GF8).__name__, GF8.order, GF8.elements)
    print(GF8.mult('a', 'a+a^2'))          # a(a + a^2) = a^2 + a^3 = 1 + a + a^2, because a^3 = 1 + a


.. parsed-literal::

    1 + x + x^3 | Field 8 ('0', '1', 'a', '1+a', 'a^2', '1+a^2', 'a+a^2', '1+a+a^2')
    1+a+a^2


.. code:: ipython3

    GF9 = galois_field(3, 2)
    G = FinalgRing(GF9)
    print(GF9.elements)
    a = G.coerce('a')
    power = G.one
    for _ in range(8):
        power = power * a
    print("a^(9-1) =", power, "|", "characteristic 3:", G.int_multiple(3, G.one) == G.zero)


.. parsed-literal::

    ('0', '1', '2', 'a', '1+a', '2+a', '2*a', '1+2*a', '2+2*a')
    a^(9-1) = 1 | characteristic 3: True


Different irreducible polynomials give **isomorphic** fields, which
finalg can confirm with ``fast_isomorphic``:

.. code:: ipython3

    F3 = FinalgRing(generate_algebra_mod_n(3))
    A = Poly([1, 0, 1], ring=F3).quotient_ring()         # F3[x]/(x^2 + 1)
    B = Poly([2, 1, 1], ring=F3).quotient_ring()         # F3[x]/(x^2 + x + 2)
    print(A.name, B.name, "| isomorphic:", bool(A.fast_isomorphic(B)))


.. parsed-literal::

    F3[x]/(1+x^2) F3[x]/(2+x+x^2) | isomorphic: True


And polynomials over the new field are polynomials like any others.
:math:`x^2 + x + 1`, irreducible over :math:`\mathbb{F}_2`, splits into
linear factors over :math:`\mathbb{F}_4`:

.. code:: ipython3

    GF4 = FinalgRing(galois_field(2, 2))
    p = Poly([1, 1, 1], ring=GF4)
    print(p.is_irreducible(), "|", [r.name for r in p.roots()])
    w = GF4.coerce('a')
    print(p == Poly.from_roots([w, w * w], ring=GF4), "|", p.gcd(Poly([w, 1], ring=GF4)))


.. parsed-literal::

    False | ['a', '1+a']
    True | a + x


Summary and Limits
------------------

What works over which rings (``ZZ``, ``QQ``, ``RR``; a *finite ring* is
any finite finalg ring, and a *finite field* a finalg ``Field``; the
Gaussian and hypercomplex rings need the optional packages):

-  **Arithmetic, evaluation, ``derivative``, text and LaTeX:** every
   ring.
-  **``divmod``** (the leading coefficient of the divisor must be a
   unit): every ring, with the caveat that ``RR`` rounds.
-  **``from_roots``:** every ring with an identity.
-  **``gcd``:** ``ZZ``, ``QQ``, ``QI`` and finite fields.
-  **``xgcd``, ``lcm``:** ``QQ``, ``QI`` and finite fields.
-  **``roots``** (exact): ``ZZ``, ``QQ`` and finite rings.
-  **``numeric_roots``:** ``ZZ``, ``QQ``, ``RR``, ``ZI``, ``QI``.
-  **``is_irreducible``:** ``ZZ``, ``QQ``, ``QI`` and finite fields.
-  **``quotient_ring``:** finite commutative rings with an identity.
   **``galois_field``:** prime powers.

Things to keep in mind:

-  ``gcd``, ``xgcd``, ``lcm``, ``monic``, root multiplicities and
   quotient rings need a **commutative** ring. Arithmetic, evaluation,
   the derivative and ``divmod`` (on either side) also work over
   noncommutative rings.
-  Over ``RR``, rounding means identities like :math:`p = qd + r` hold
   only approximately, and exact zero tests are not meaningful, which is
   why gcd refuses it.
-  Rings without a multiplicative identity can be used, but there is no
   ``x`` (the variable needs ``1``), so ``Poly.variable``,
   ``from_roots`` and quotient rings are not available over them.
-  ``Poly.from_roots`` and ``roots`` use the coefficient ring’s own
   elements, so roots over ``ZZ`` are ints, over ``QQ`` are
   ``Fraction``\ s and over a finalg ring are finalg elements.

Not (yet) implemented: factorization into irreducibles, exact roots and
gcd over ``ZI``, Conway polynomials for the standard presentation of
finite fields, and multivariate polynomials.

The next chapter shows how to move polynomials to and from NumPy and
SymPy, and how to use the optional packages ``gint`` (Gaussian integers)
and ``hyprat`` (quaternions and other hypercomplex numbers).
