Polynomials
===========

``finalg.poly`` provides univariate **polynomials over a ring**
:math:`R`, where the ring, also called the *coefficient ring*, can be an
ordinary number system (integers, rationals, floats), **any finite ring
or field made with finalg**, or, if the optional packages are installed,
the Gaussian integers, quaternions and other hypercomplex numbers.
(Conversion to and from NumPy and SymPy, and the optional packages, are
described in the next chapter.)

The ideas behind it:

- The **set of polynomials over a ring**, :math:`R`, is denoted by
  :math:`R[x]=\left\{\sum _{i=0}^{n}a_{i}x^{i}:n\ge 0,\; a_{i} \in R\right\}`,
  where :math:`i` is the *degree* and :math:`a_i` the *coefficient*.

- A finalg ``Poly`` is stored as a sparce mapping (dictionary)
  ``{degree:coefficient}``, where *degrees* are non-negative integers
  and *coefficients* are non-zero elements of a ring, :math:`R`.

- Two polynomials are **equal only if they have the same dictionary of
  coefficients**.

- A univariate polynomial has a single variable associated with it
  (:math:`x` by default) called a **formal indeterminate**. It is a
  placeholder symbol, not an unknown element of :math:`R` to be solved
  for. However, when it is interpreted as an element of :math:`R` then
  the polynomial defines a function, :math:`p:R \rightarrow R`.

- Over a finite ring, **different polynomials can still define the same
  function**. For example, in :math:`Z_2[x] = \{0,1\}`, :math:`x^2` and
  :math:`x` are different polynomials but both send 0 to 0 and 1 to 1.
  The method ``same_function`` tests for this weaker, function-level
  equality.

- A ``Poly`` “knows” its **coefficient ring**, which supplies ``zero``,
  ``one``, inverses, parsing and formatting. Polynomials are immutable
  and hashable.

Everything here is imported from ``finalg.poly``; ``Poly`` is also
available as ``finalg.Poly``.

.. code:: ipython3

    >>> import finalg as fg
    >>> from finalg import generate_algebra_mod_n  # n prime => Field, otherwise => Ring
    >>> from finalg.poly import Poly, ZZ, QQ, RR, FinalgRing  # ZZ: integers, QQ: rationals, RR: reals
    
    >>> p = Poly([-2, -4, 1])  # integer coefficients, lowest degree first
    >>> print(f"{    p  = }")
    >>> print(f"{str(p) = }")
    >>> print(f"{p.ring = }")  # default ring is the integers (ZZ)
    >>> print(f"{ p * p = }")  # arithmetic 
    >>> print(f"{  p(1) = }")  # Poly as a function
    >>> p                      # in Jupyter notebook, a "bare" Poly prints using Latex


.. parsed-literal::

        p  = Poly([-2, -4, 1])
    str(p) = '-2 - 4*x + x^2'
    p.ring = ZZ
     p * p = Poly([4, 16, 12, -8, 1])
      p(1) = -5




.. math::

    -2 - 4x + x^{2}



Here are some similar calculations over the finalg ring,
:math:`\mathbb{Z}_4` (the integers mod 4):

.. code:: ipython3

    >>> Z4 = FinalgRing(generate_algebra_mod_n(4))
    >>> q = Poly([1, 2, 3], ring=Z4)
    >>> print(f"{   q   = !s}")
    >>> print(f"{ q * q = !s}")
    >>> print(f"{q.ring = !s}")


.. parsed-literal::

       q   = 1 + 2*x + 3*x^2
     q * q = 1 + 2*x^2 + x^4
    q.ring = FinalgRing(<Z4>)


Making Polynomials
------------------

A polynomial can be made from: \* a list of coefficients (lowest degree
first), or \* a ``{degree: coefficient}`` dictionary, or \* text in the
same format that ``str`` writes.

By default, the variable is ``x``, but this can be changed by setting
``var=``.

.. code:: ipython3

    >>> print(Poly([1, 2, 3]))                     # a list: 1 + 2x + 3x^2
    >>> print(Poly({0: 1, 5: 2}))                  # a dict, convenient for sparse polynomials
    >>> print(Poly("-2 - 4*x + x^2"))              # text
    >>> print(Poly([1, 2, 3], var="t"))            # another variable name (symbol)
    >>> print(Poly.parse("1 + 2*s", var="s").var)  # supply Poly.parse method with variable name


.. parsed-literal::

    1 + 2*x + 3*x^2
    1 + 2*x^5
    -2 - 4*x + x^2
    1 + 2*t + 3*t^2
    s


The class methods, ``monomial`` and ``variable``, also produce
polynomials.

Given a coefficient, degree, ring (default :math:`\mathbb{Z}`), and
variable (default x), ``monomial`` produces a polynomial made of a
single term, e.g., :math:`3x^2` over :math:`\mathbb{Z}`.

.. code:: ipython3

    >>> Poly.monomial(3, 2)




.. math::

    3x^{2}



.. code:: ipython3

    >>> Poly.monomial(3, 2, var='u')




.. math::

    3u^{2}



``variable`` requires that the ring have an identity element, and
produces a polynomial consisting only of the variable where the
coefficient is the identity element.

.. code:: ipython3

    >>> v = Poly.variable()
    >>> v




.. math::

    x



.. code:: ipython3

    >>> print(type(v))
    >>> print(v.ring)
    >>> print(v.ring.one)
    >>> print((v - 1) * (v + 1) * (v ** 2 + 1))


.. parsed-literal::

    <class 'finalg.poly.polynomial.Poly'>
    ZZ
    1
    -1 + x^4


A polynomial reports its ``degree`` (the zero polynomial has degree -1),
its ``leading_coefficient``, and each coefficient by indexing. ``repr``
shows what you would type to get it back.

.. code:: ipython3

    >>> print(f"{Poly([]).degree = }\n")
    
    >>> p = Poly([5, 0, 0, 7])
    >>> print(f"{p = !r}  # repr")
    >>> print(f"{p = !s}  # str")
    >>> print(f"{p.degree = }")
    >>> print(f"{p.leading_coefficient = }")
    >>> print(f"{p.coefficients() = }")
    >>> print(f"{p.items() = }")
    >>> print(f"{p[3] = }")
    >>> print(f"{p[1] = }")
    >>> print(f"{p[10] = }")


.. parsed-literal::

    Poly([]).degree = -1
    
    p = Poly([5, 0, 0, 7])  # repr
    p = 5 + 7*x^3  # str
    p.degree = 3
    p.leading_coefficient = 7
    p.coefficients() = [5, 0, 0, 7]
    p.items() = [(0, 5), (3, 7)]
    p[3] = 7
    p[1] = 0
    p[10] = 0


If you do not provide a ``ring``, it is inferred from the coefficients:
\* ints imply ``ZZ``, \* ``Fraction``\ s imply ``QQ``, \* floats imply
``RR``, and \* finalg elements imply a ``FinalgRing``.

.. code:: ipython3

    >>> from fractions import Fraction
    >>> print(repr(Poly([Fraction(1, 2), 1])))
    >>> print(repr(Poly([0.5, 1])))
    >>> print(f"{repr(Poly([1, 2]))} ==> {Poly([1, 2]).ring}")


.. parsed-literal::

    Poly([Fraction(1, 2), Fraction(1, 1)], ring=QQ)
    Poly([0.5, 1.0], ring=RR)
    Poly([1, 2]) ==> ZZ


Coefficient Rings
-----------------

- **``ZZ``**: Python ``int``.
- **``QQ``**: ``fractions.Fraction``.
- **``RR``**: ``float``. Arithmetic rounds, so the ring axioms hold only
  approximately.
- **``FinalgRing(R)``**: the elements of any finalg ``Ring`` or
  ``Field``: finite, possibly with zero divisors, noncommutative, or
  without an identity.
- **``ZI``, ``QI``**: ``gint.Zi`` and ``gint.Qi`` (optional package
  ``gint``: Gaussian integers, not pypi vers.).
- **``HyRing(signs)``, ``HU``**: ``hyprat.Hy`` and ``hyprat.Hu``
  (optional package ``hyprat``: hypercomplex rational numbers and
  Hurwitz integers).

Coefficients of a ``FinalgRing`` may be given as ``Element``\ s, as
element **names** (strings), or as ints. An int ``n`` means *n times the
multiplicative identity*, which is not necessarily the element named
``'n'``.

.. code:: ipython3

    >>> z4 = FinalgRing(generate_algebra_mod_n(4))
    >>> print(Poly(['1', '2', '1'], ring=z4))  # the elements named '1' and '2' in Z4
    
    >>> p4 = Poly([1, 2, 5], ring=z4)          # ints: 5 * 1 = 1 in Z4
    >>> print(f"\n{p4 = !s}")
    >>> print(f"{p4[1] = }")
    >>> print(type(p4[1]).__name__)     # second element str name & type


.. parsed-literal::

    1 + 2*x + x^2
    
    p4 = 1 + 2*x + x^2
    p4[1] = 2
    Element


Any finalg ring will do. Here are polynomials over the ring of all 2×2
matrices with entries in :math:`Z_2` (a **noncommutative** ring with 16
elements), and over a **powerset ring**, where addition is symmetric
difference and multiplication is intersection.

.. code:: ipython3

    >>> z2 = generate_algebra_mod_n(2)
    >>> M, nm2mat, mat2nm = fg.generate_nxn_matrix_algebra(z2)
    
    >>> MR = FinalgRing(M)                       # the ring of 2x2 matrices over Z2
    >>> print(f"{MR.is_commutative = }")
    >>> print(f" {len(MR.elements) = }")
    >>> print(f"           {MR.one = }")
    >>> print(f"{MR.one} maps to \n{nm2mat[MR.one.name]}\n")
    
    >>> elem = 'a6'
    >>> pm6 = Poly([elem, MR.one], ring=MR)
    >>> print(f"{elem}  maps to \n{nm2mat[elem]}")
    >>> print(f"{    pm6  = !r}")
    >>> print(f"{str(pm6) = }")


.. parsed-literal::

    MR.is_commutative = False
     len(MR.elements) = 16
               MR.one = a9
    a9 maps to 
    [['1' '0']
     ['0' '1']]
    
    a6  maps to 
    [['0' '1']
     ['1' '0']]
        pm6  = Poly(['a6', 'a9'], ring=FinalgRing(<Z2_2x2>))
    str(pm6) = 'a6 + x'


.. code:: ipython3

    >>> PR2 = FinalgRing(fg.generate_powerset_ring(2))
    >>> print(PR2.elements)
    >>> print(Poly([PR2.elements[1], PR2.elements[2]], ring=PR2))


.. parsed-literal::

    ({}, {0}, {1}, {0, 1})
    {0} + {1}*x


A ring need not have an identity. For example, the *even* residues mod 8
(the ring :math:`2\mathbb{Z}/8\mathbb{Z}`) have none, so there is no way
to write ``x`` itself, and an int other than 0 does not name an element.

.. code:: ipython3

    >>> values = [0, 2, 4, 6]
    >>> add  = [[values.index((a + b) % 8) for b in values] for a in values]
    >>> mult = [[values.index((a * b) % 8) for b in values] for a in values]
    >>> _2Z8 = fg.make_finite_algebra("2Z8",
    >>>                               "Even residues mod 8",
    >>>                               [str(v) for v in values], add, mult)
    >>> _2Z8




.. parsed-literal::

    Ring(
    '2Z8',
    'Even residues mod 8',
    ('0', '2', '4', '6'),
    [[0, 1, 2, 3], [1, 2, 3, 0], [2, 3, 0, 1], [3, 0, 1, 2]],
    [[0, 0, 0, 0], [0, 2, 0, 2], [0, 0, 0, 0], [0, 2, 0, 2]]
    )



.. code:: ipython3

    >>> EVEN = FinalgRing(_2Z8)
    >>> print(f"{EVEN = }")
    >>> print(f"{EVEN.one = }")
    >>> p = Poly(['2', '4', '6'], ring=EVEN)
    >>> print(p)
    >>> print(p * p)
    >>> 
    >>> print()
    >>> try:
    >>>     print(Poly.variable(EVEN))
    >>> except ValueError as err_msg:
    >>>     print("ValueError:", err_msg)
    >>> 
    >>> print()
    >>> try:
    >>>     print(Poly.monomial('4', 3, EVEN))
    >>> except ValueError as err_msg:
    >>>     print("ValueError:", err_msg)


.. parsed-literal::

    EVEN = FinalgRing(<2Z8>)
    EVEN.one = None
    2 + 4*x + 6*x^2
    4 + 4*x^4
    
    ValueError: FinalgRing(<2Z8>) has no multiplicative identity, so 'x' by itself is not a polynomial over it
    
    4*x^3


Arithmetic
----------

``+``, ``-``, ``*`` and ``**`` work as you would expect, with scalars
allowed on either side. An **int times a polynomial** is repeated
addition, which makes sense even in a ring without an identity.

.. code:: ipython3

    >>> x = Poly.variable()
    >>> p = x ** 2 + 3 * x + 2
    >>> q = x + 1
    >>> print(f"     {p = }")
    >>> print(f"     {q = }")
    >>> print(f" {p + q = }    = {p + q}")
    >>> print(f" {p - q = }    = {p - q}")
    >>> print(f" {p * q = } = {p * q}")
    >>> print(f"{q ** 3 = } = {q ** 3}\n")
    
    >>> print(2 * p)
    >>> print(p * 2)
    >>> print(p + 10)
    >>> print(1 - q)


.. parsed-literal::

         p = Poly([2, 3, 1])
         q = Poly([1, 1])
     p + q = Poly([3, 4, 1])    = 3 + 4*x + x^2
     p - q = Poly([1, 2, 1])    = 1 + 2*x + x^2
     p * q = Poly([2, 5, 4, 1]) = 2 + 5*x + 4*x^2 + x^3
    q ** 3 = Poly([1, 3, 3, 1]) = 1 + 3*x + 3*x^2 + x^3
    
    4 + 6*x + 2*x^2
    4 + 6*x + 2*x^2
    12 + 3*x + x^2
    -x


**Zero divisors** make the degree of a product drop, and can even make a
product of nonzero polynomials zero.

For example, in :math:`\mathbb{Z}_4[x]`:

:math:`(2 + 2x)^2 = 4 + 8x + 4x^2 = 0 \text{\ mod\ } 4`

:math:`(1 + 2x)^2 = 1 + 4x + 4x^2 = 1 \text{\ mod\ } 4`

.. code:: ipython3

    >>> a = Poly([2, 2], ring=Z4)
    >>> print(f"{      a    = !s}")
    >>> print(f"{    a * a  = }")  # (2 + 2x)^2 = 4 + 8x + 4x^2 = 0 mod 4
    >>> print(f"{str(a * a) = }\n")
    
    >>> b = Poly([1, 2], ring=Z4)
    >>> print(f"{       b    = !s}")
    >>> print(f"{    b ** 2  = }")  # (1 + 2x)**2 = 1 + 4x + 4x^2 = 1 mod 4
    >>> print(f"{str(b ** 2) = }")


.. parsed-literal::

          a    = 2 + 2*x
        a * a  = Poly([], ring=FinalgRing(<Z4>))
    str(a * a) = '0'
    
           b    = 1 + 2*x
        b ** 2  = Poly(['1'], ring=FinalgRing(<Z4>))
    str(b ** 2) = '1'


Over a **noncommutative** ring the order of the factors matters, and so
does how a scalar is multiplied (from left or from right):

A Side Note on ``FinalgRing`` and ``coerce``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An algebra’s elements are typically just strings:

.. code:: ipython3

    >>> z4 = generate_algebra_mod_n(4)
    >>> print(f"{type(z4) = }")
    >>> print(f"{z4.elements = }")


.. parsed-literal::

    type(z4) = <class 'finalg.ring.Ring'>
    z4.elements = ('0', '1', '2', '3')


The class ``FinalgRing`` is a wrapper for rings & fields that, among
other things, maps each string element name to an instance of
``Element``:

.. code:: ipython3

    >>> w4 = FinalgRing(z4)
    >>> print(f"{w4 = }")
    >>> print(w4.elements)
    >>> print(type(w4.elements[1]))


.. parsed-literal::

    w4 = FinalgRing(<Z4>)
    (0, 1, 2, 3)
    <class 'finalg.element.Element'>


The ``FinalgRing`` method ``coerce`` uses the mapping to return an
``Element`` given it’s corresponding string value:

.. code:: ipython3

    >>> one = w4.coerce('1')
    >>> print(type(one))
    >>> print(one)


.. parsed-literal::

    <class 'finalg.element.Element'>
    1


**Now, back to Arithmetic**\ …

.. code:: ipython3

    >>> X, Y = MR.coerce('a6'), MR.coerce('a7')
    >>> print(f"{X = } and {Y = }")
    >>> print(f"{X * Y = }")
    >>> print(f"{Y * X = }\n")
    
    >>> p = Poly([X, 1], ring=MR)  # X + x
    >>> q = Poly([Y, 1], ring=MR)  # Y + x
    >>> print(f"{p = }")
    >>> print(f"{q = }")
    >>> print(f"{str(p) = }")
    >>> print(f"{str(q) = }\n")
    
    >>> print(f"{str(p * Y) = }")
    >>> print(f"{str(Y * p) = }")
    >>> print(f"{str(p * q) = }")
    >>> print(f"{str(q * p) = }")


.. parsed-literal::

    X = a6 and Y = a7
    X * Y = a13
    Y * X = a11
    
    p = Poly(['a6', 'a9'], ring=FinalgRing(<Z2_2x2>))
    q = Poly(['a7', 'a9'], ring=FinalgRing(<Z2_2x2>))
    str(p) = 'a6 + x'
    str(q) = 'a7 + x'
    
    str(p * Y) = 'a13 + a7*x'
    str(Y * p) = 'a11 + a7*x'
    str(p * q) = 'a13 + a1*x + x^2'
    str(q * p) = 'a11 + a1*x + x^2'


Polynomial arithmetic always satisfies the ring axioms (up to rounding,
for floats), which the test suite checks over many rings. Here is a
quick spot check over the matrix ring:

.. code:: ipython3

    >>> import random
    >>> rng = random.Random(1)
    >>> def rand():
    >>>     return Poly([rng.choice(MR.elements) for _ in range(rng.randint(0, 4))],
    >>>                 ring=MR)
    >>> ok = True
    >>> for _ in range(200):
    >>>     a, b, c = rand(), rand(), rand()
    >>>     ok &= (a * b) * c == a * (b * c) \
    >>>       and a * (b + c) == a * b + a * c \
    >>>       and (a + b) * c == a * c + b * c
    >>> print("associative and distributive on 200 random triples:", ok)


.. parsed-literal::

    associative and distributive on 200 random triples: True


Evaluation and Composition
--------------------------

``p(r)`` evaluates :math:`\sum a_i r^i` (coefficients on the **left**).
Over a noncommutative ring, ``p.evaluate(r, coefficients="right")``
gives :math:`\sum r^i a_i` instead. Calling a polynomial with a
polynomial composes them.

.. code:: ipython3

    >>> p = Poly([1, 2, 3])
    >>> q = Poly([0, 1, 1])
    >>> r = Poly([0, 1])
    
    >>> print(f"{str(p) = }")
    >>> print(f"{str(q) = }")
    >>> print(f"{str(r) = }\n")
    
    >>> print(f"{p(2) = }")
    >>> print(f"{str(p(q)) = }")
    >>> print(f"{str(p(r ** 2)) = }\n")


.. parsed-literal::

    str(p) = '1 + 2*x + 3*x^2'
    str(q) = 'x + x^2'
    str(r) = 'x'
    
    p(2) = 17
    str(p(q)) = '1 + 2*x + 5*x^2 + 6*x^3 + 3*x^4'
    str(p(r ** 2)) = '1 + 2*x^2 + 3*x^4'
    


.. code:: ipython3

    >>> p = Poly([X, Y, 1], ring=MR)  # X + Y x + x^2
    >>> print(f"{p.evaluate(X, coefficients="left" ) = }")
    >>> print(f"{p.evaluate(X, coefficients="right") = }")


.. parsed-literal::

    p.evaluate(X, coefficients="left" ) = a4
    p.evaluate(X, coefficients="right") = a2


Over a noncommutative ring, :math:`(pq)(r)` need not equal
:math:`p(r)\,q(r)`, so evaluation is *not* a ring homomorphism.

A matrix can be substituted into a polynomial whose coefficients are
matrices. As a check, the **Cayley–Hamilton theorem** says that a matrix
satisfies its own **characteristic polynomial**,
:math:`x^2 - (\operatorname{tr}A)\,x + \det A`. Over
:math:`\mathbb{Z}_2` this expression simplifies to
:math:`x^2 + (a+d)x + (ad-bc)`, and it is verified for every one of the
16 matrices, below.

.. code:: ipython3

    >>> def char_poly(A):
    >>>     a, b, c, d = (int(A[i, j]) for i in (0, 1) for j in (0, 1))
    >>>     return Poly([(a * d - b * c) % 2, (a + d) % 2, 1], ring=MR)   # ints mean multiples of the identity matrix
    
    >>> print(all(char_poly(nm2mat[n])(MR.coerce(n)) == MR.zero for n in nm2mat), "(all 16 matrices)")
    >>> print(char_poly(nm2mat['a7']))


.. parsed-literal::

    True (all 16 matrices)
    a9 + x + x^2


Over a finite ring, two different polynomials can define the **same
function**. Equality compares coefficients; ``same_function`` compares
values:

.. code:: ipython3

    >>> Z2 = FinalgRing(generate_algebra_mod_n(2))
    >>> a = Poly([0, 1, 1], ring=Z2)             # x + x^2
    >>> print(f"{str(a) = }")
    >>> print(f"{Z2.elements = }")
    >>> print(f"{[a(t) for t in Z2.elements] = }\n")
    
    >>> print(f"{            a == Poly([], ring=Z2)  = }")
    >>> print(f"{a.same_function( Poly([], ring=Z2)) = }")


.. parsed-literal::

    str(a) = 'x + x^2'
    Z2.elements = (0, 1)
    [a(t) for t in Z2.elements] = [0, 0]
    
                a == Poly([], ring=Z2)  = False
    a.same_function( Poly([], ring=Z2)) = True


Text and Display
----------------

``str(p)`` writes terms in ascending degree with an explicit ``*``, and
parentheses around compound coefficients. The text is parsed by
``Poly(text, ring=...)``, so the two form a round trip. ``p.latex()``
provides LaTeX output, and in a Jupyter notebook a bare ``p`` displays
as typeset math.

.. code:: ipython3

    >>> p = Poly([1, -3, 3, -1])
    >>> print(f"{       p  = }")
    >>> print(f"{   str(p) = }")
    >>> print(f"{Poly(str(p)) == p = }")  # round trip
    >>> print(f"{p.latex() = }")
    >>> p


.. parsed-literal::

           p  = Poly([1, -3, 3, -1])
       str(p) = '1 - 3*x + 3*x^2 - x^3'
    Poly(str(p)) == p = True
    p.latex() = '1 - 3x + 3x^{2} - x^{3}'




.. math::

    1 - 3x + 3x^{2} - x^{3}



Here’s the same thing over :math:`\mathbb{Z}_4`:

.. code:: ipython3

    >>> q = Poly(['1', '2', '3'], ring=Z4)
    >>> print(f"{    q  = }")
    >>> print(f"{str(q) = }")
    >>> print(f"{Poly(str(q), ring=Z4) == q = }")  # round trip
    >>> print(f"{q.latex() = }")
    >>> q


.. parsed-literal::

        q  = Poly(['1', '2', '3'], ring=FinalgRing(<Z4>))
    str(q) = '1 + 2*x + 3*x^2'
    Poly(str(q), ring=Z4) == q = True
    q.latex() = '1 + 2x + 3x^{2}'




.. math::

    1 + 2x + 3x^{2}



.. code:: ipython3

    >>> print(f"{str(Poly([MR.coerce('a6'), 1], ring=MR)) = }")  # elements print as their names


.. parsed-literal::

    str(Poly([MR.coerce('a6'), 1], ring=MR)) = 'a6 + x'


The variable cannot have the same name as an element of the ring (or the
text could not be read back), and it must be an identifier:

.. code:: ipython3

    >>> for var in ['a6', '2']:
    >>>     try:
    >>>         Poly([1, 1], ring=MR, var=var)
    >>>     except ValueError as e:
    >>>         print("ValueError:", e)
    >>>     print()


.. parsed-literal::

    ValueError: 'a6' cannot be the variable, because it is already a symbol of FinalgRing(<Z2_2x2>)
    
    ValueError: The variable name must be an identifier, not '2'
    


Division with Remainder
-----------------------

``divmod(p, d)``, ``p // d`` and ``p % d`` give the quotient ``q`` and
remainder ``r`` with

.. math:: p = q\,d + r,\qquad \deg(r) < \deg(d),

which are unique when the **leading coefficient of ``d`` is a unit** of
the ring.

Over a noncommutative ring, ``p.divmod(d, side="left")`` divides on the
other side: :math:`p = d\,q + r`.

.. code:: ipython3

    >>> p = Poly([-6, 1, 1, 1])
    >>> d = Poly([1, 1])
    >>> print(f"{p = !s}")
    >>> print(f"{d = !s}")
    
    >>> q, r = divmod(p, d)
    >>> print(f"\n# q, r = divmod(p, d)")
    >>> print(f"{q = !s}")
    >>> print(f"{r = !s}")
    
    >>> print(f"\n{q * d + r == p = }")
    >>> print(f"({q}) * ({d}) + ({r}) = ({q * d + r})")
    >>> print(f"{r.degree < d.degree = }")
    
    >>> print(f"\n{p // d == q = }")
    >>> print(f"({p}) // {d} = {p // d}")


.. parsed-literal::

    p = -6 + x + x^2 + x^3
    d = 1 + x
    
    # q, r = divmod(p, d)
    q = 1 + x^2
    r = -7
    
    q * d + r == p = True
    (1 + x^2) * (1 + x) + (-7) = (-6 + x + x^2 + x^3)
    r.degree < d.degree = True
    
    p // d == q = True
    (-6 + x + x^2 + x^3) // 1 + x = 1 + x^2


Division over ``ZZ`` never produces floats. Dividing by ``2x + 1`` is
refused, because 2 is not a unit of the integers, but the same division
works over the rationals:

.. code:: ipython3

    >>> p1 = Poly([1, 2, 3])
    >>> p2 = Poly([1, 2])
    >>> print(f"{p1 = !s}")
    >>> print(f"{p2 = !s}\n")
    >>> 
    >>> try:
    >>>     p1 // p2
    >>> except ValueError as e:
    >>>     print("ValueError:", e)


.. parsed-literal::

    p1 = 1 + 2*x + 3*x^2
    p2 = 1 + 2*x
    
    ValueError: Cannot divide: the leading coefficient 2 of the divisor is not a unit of ZZ


.. code:: ipython3

    >>> try:
    >>>     p1 // 0
    >>> except ZeroDivisionError as e:
    >>>     print("ZeroDivisionError:", e)


.. parsed-literal::

    ZeroDivisionError: polynomial division by zero


Over a ring with zero divisors, ``ring.inverse(a)`` and
``ring.is_unit(a)`` say what can be divided by.

In :math:`\mathbb{Z}_6` only 1 and 5 are units:

.. code:: ipython3

    >>> z6 = FinalgRing(generate_algebra_mod_n(6))
    >>> print([(a.name, z6.is_unit(a)) for a in z6.elements])
    
    >>> p = Poly([1, 2, 3, 4], ring=z6)
    >>> d = Poly([1, 5], ring=z6)
    >>> print(f"\n{p = !s}")
    >>> print(f"{d = !s}")
    
    >>> q, r = divmod(p, d)
    >>> print(f"\n# q, r = divmod(p, d)")
    >>> print(f"{q = !s}")
    >>> print(f"{r = !s}")
    
    >>> print(f"\n{q * d + r == p = }")


.. parsed-literal::

    [('0', False), ('1', True), ('2', False), ('3', False), ('4', False), ('5', True)]
    
    p = 1 + 2*x + 3*x^2 + 4*x^3
    d = 1 + 5*x
    
    # q, r = divmod(p, d)
    q = 3 + 5*x + 2*x^2
    r = 4
    
    q * d + r == p = True


Over the matrices the two sides give different answers:

.. code:: ipython3

    >>> p = Poly([X, Y, 1, X], ring=MR)
    >>> d = Poly([Y, X], ring=MR)  # leading coefficient X is invertible here
    >>> print(f"{p = !s}")
    >>> print(f"{d = !s}\n")
    
    >>> q_right, r_right = p.divmod(d)  # Right
    >>> q_left,  r_left  = p.divmod(d, side="left")  # Left
    
    >>> print(f"{q_right = !s}")
    >>> print(f"{r_right = !s}\n")
    >>> print(f"{ q_left = !s}")
    >>> print(f"{ r_left = !s}")


.. parsed-literal::

    p = a6 + a7*x + x^2 + a6*x^3
    d = a7 + a6*x
    
    q_right = a12 + a13*x + x^2
    r_right = a14
    
     q_left = a10 + a11*x + x^2
     r_left = a14


Derivatives and Polynomials from Roots
--------------------------------------

Derivatives
~~~~~~~~~~~

``derivative(n)`` is the **formal** derivative
:math:`\sum i\,a_i x^{i-1}`, so it exists over every ring (it uses
integer multiples, not division), and it obeys the product rule over
commutative rings. Over a ring of characteristic :math:`p`, it can lose
terms. For example, the derivative of :math:`x^p` is 0.

.. code:: ipython3

    >>> p = Poly([1, 2, 3, 4])
    >>> print(f"{p = !s}")
    >>> print(f"{ p.derivative() = !s}")
    >>> print(f"{p.derivative(2) = !s}")
    >>> print(f"{p.derivative(4) = !s}\n")


.. parsed-literal::

    p = 1 + 2*x + 3*x^2 + 4*x^3
     p.derivative() = 2 + 6*x + 12*x^2
    p.derivative(2) = 6 + 24*x
    p.derivative(4) = 0
    


In :math:`\mathbb{Z}_5`, :math:`(x^5 + x)' = 5x^4 + 1 = 1`, as shown
below.

.. code:: ipython3

    >>> z5 = FinalgRing(generate_algebra_mod_n(5))
    >>> q = Poly({5: 1, 1: 1}, ring=z5)
    >>> print(f"{q = !s}")
    >>> print(f"{q.derivative() = !s}")


.. parsed-literal::

    q = x + x^5
    q.derivative() = 1


The product rule:

.. code:: ipython3

    >>> a = Poly([1, 2, 0, 1])
    >>> b = Poly([3, 0, 5])
    >>> print((a * b).derivative() == (a.derivative() * b) + (a * b.derivative()))


.. parsed-literal::

    True


From Roots
~~~~~~~~~~

``Poly.from_roots(roots)`` multiplies :math:`(x - r)` for each root, in
the order given. Over a noncommutative ring, only the *last* root is
guaranteed to be a root (evaluating with coefficients on the left).

.. code:: ipython3

    >>> roots = [1, 2, 3]
    >>> print(f"{roots = }")
    >>> f = Poly.from_roots(roots)
    >>> print(f"{f = !s}  # from roots")
    >>> for r in roots:
    >>>     print(f"f({r}) = {f(r)!s}")


.. parsed-literal::

    roots = [1, 2, 3]
    f = -6 + 11*x - 6*x^2 + x^3  # from roots
    f(1) = 0
    f(2) = 0
    f(3) = 0


.. code:: ipython3

    >>> roots = [Fraction(1, 2), Fraction(-1, 3)]
    >>> print(f"{roots = }")
    >>> f = Poly.from_roots(roots)
    >>> print(f"{f = !s}  # from roots")
    >>> for r in roots:
    >>>     print(f"f({r}) = {f(r)!s}")


.. parsed-literal::

    roots = [Fraction(1, 2), Fraction(-1, 3)]
    f = -(1/6) - (1/6)*x + x^2  # from roots
    f(1/2) = 0
    f(-1/3) = 0


.. code:: ipython3

    >>> roots = [1, 1]
    >>> print(f"{roots = }")
    >>> f = Poly.from_roots(roots, ring=FinalgRing(z4))
    >>> print(f"{f = !s}  # from roots")
    >>> for r in roots:
    >>>     print(f"f({r}) = {f(r)!s}")


.. parsed-literal::

    roots = [1, 1]
    f = 1 + 2*x + x^2  # from roots
    f(1) = 0
    f(1) = 0


.. code:: ipython3

    >>> Poly.from_roots([])




.. math::

    1



Greatest Common Divisors, Least Common Multiples, and Roots
-----------------------------------------------------------

``gcd`` works over ``ZZ`` and over **exact fields**: ``QQ``, and every
finite field. A gcd is **monic** over a field, and has a positive
leading coefficient over ``ZZ``, where the content (the gcd of the
coefficients) is part of the answer. ``xgcd`` gives Bézout’s identity,
and ``lcm`` the monic least common multiple. A polynomial is *monic* if
it is a non-zero single-variable polynomial with leading coefficient
equal to 1.

.. code:: ipython3

    >>> x = Poly([-1, 1])
    >>> y = Poly([1, 1])
    >>> print(f"{x = !s}")
    >>> print(f"{y = !s}")
    >>> a = x * y
    >>> b = y * y
    >>> print(f"a = x * y = {a!s}")
    >>> print(f"b = y * y = {b!s}")
    >>> print(f"{a.gcd(b) == y = }")


.. parsed-literal::

    x = -1 + x
    y = 1 + x
    a = x * y = -1 + x^2
    b = y * y = 1 + 2*x + x^2
    a.gcd(b) == y = True


.. code:: ipython3

    >>> print(Poly([2, 4]).gcd(Poly([4, 8, 4])))
    >>> print(Poly([6, 0, 6]).gcd(Poly([-9, 0, 9])))


.. parsed-literal::

    2
    3


.. code:: ipython3

    >>> aq = Poly([-1, 0, 1], ring=QQ)
    >>> bq = Poly([1, 2, 1], ring=QQ)
    >>> print(f"{aq = !s}")
    >>> print(f"{bq = !s}\n")
    
    >>> g, s, t = aq.xgcd(bq)
    >>> print(f"{g = !s}")
    >>> print(f"{s = !s}")
    >>> print(f"{t = !s}")
    >>> print(f"{s * aq + t * bq == g = }")
    >>> print(f"{aq.lcm(bq) = !s}")


.. parsed-literal::

    aq = -1 + x^2
    bq = 1 + 2*x + x^2
    
    g = 1 + x
    s = -(1/2)
    t = (1/2)
    s * aq + t * bq == g = True
    aq.lcm(bq) = -1 - x + x^2 + x^3


Floating-point and non-field rings are refused, because the Euclidean
algorithm needs exact arithmetic and division by every nonzero element:

.. code:: ipython3

    >>> for ring in (RR, Z4):
    >>>     try:
    >>>         Poly([1, 1], ring=ring).gcd(Poly([1], ring=ring))
    >>>     except TypeError as e:
    >>>         print("TypeError:", e)


.. parsed-literal::

    TypeError: gcd needs exact arithmetic, and RR rounds
    TypeError: gcd needs coefficients in a field, and FinalgRing(<Z4>) is not one


``roots()`` gives the exact roots, as a list, or, with
``multiplicities=True``, as a dictionary. Over ``ZZ`` and ``QQ`` it uses
the rational root theorem; over a **finite ring** it tries every
element, so it also works with zero divisors:

.. code:: ipython3

    >>> print(f"{Poly([-6, 11, -6, 1]).roots() = }")
    >>> print(f"{Poly([0, 0, -1, 0, 1]).roots(multiplicities=True) = }")
    >>> print(f"{Poly([-1, 2], ring=QQ).roots() = }")
    >>> print(f"{Poly([-1, 2]).roots() = }", "(no integer roots)")
    >>> z8 = FinalgRing(generate_algebra_mod_n(8))
    >>> r = Poly([-1, 0, 1], ring=z8).roots()  # x^2 = 1 has four solutions in Z8
    >>> print([a.name for a in r], "-- more roots than the degree, due to zero divisors")
    >>> print({k.name: m for k, m in Poly.from_roots([1, 1, 2], ring=z5).roots(multiplicities=True).items()})


.. parsed-literal::

    Poly([-6, 11, -6, 1]).roots() = [1, 2, 3]
    Poly([0, 0, -1, 0, 1]).roots(multiplicities=True) = {-1: 1, 0: 2, 1: 1}
    Poly([-1, 2], ring=QQ).roots() = [Fraction(1, 2)]
    Poly([-1, 2]).roots() = [] (no integer roots)
    ['1', '3', '5', '7'] -- more roots than the degree, due to zero divisors
    {'1': 2, '2': 1}


For approximate roots of numeric polynomials there is
``numeric_roots()``, which uses NumPy:

.. code:: ipython3

    >>> p = Poly([-2.0, 0.0, 1.0])
    >>> print(f"{p = } = {p!s}")
    >>> print(f"{p.numeric_roots() = }\n")
    
    >>> q = Poly([1, 0, 1])
    >>> print(f"{q = } = {q!s}")
    >>> print(f"{q.numeric_roots() = }")


.. parsed-literal::

    p = Poly([-2.0, 0.0, 1.0], ring=RR) = -2.0 + x^2
    p.numeric_roots() = array([-1.41421356,  1.41421356])
    
    q = Poly([1, 0, 1]) = 1 + x^2
    q.numeric_roots() = array([0.-1.j, 0.+1.j])


Irreducible Polynomials and Finite Fields
-----------------------------------------

``is_irreducible()`` is decided over every **finite field** (by Rabin’s
test), and over ``ZZ``, ``QQ`` and ``QI`` (the last three by SymPy). A
polynomial over ``ZZ`` with a common factor in its coefficients is not
irreducible, so ``2x + 2`` is not. Over a finite field there is a handy
check: the number of monic irreducible polynomials of degree :math:`n`
over :math:`\mathbb{F}_2` is 2, 1, 2, 3, 6, 9, … for
:math:`n = 1, 2, 3, ...`.

.. code:: ipython3

    >>> import itertools
    >>> def monic(ring, n):
    >>>     for digits in itertools.product(ring.elements, repeat=n):
    >>>         yield Poly(dict(enumerate(reversed(digits))) | 
    >>>                    {n: ring.one}, ring=ring)
    >>> 
    >>> F2 = FinalgRing(generate_algebra_mod_n(2))
    >>> print([sum(p.is_irreducible() for p in monic(F2, n))
    >>>        for n in range(1, 7)])


.. parsed-literal::

    [2, 1, 2, 3, 6, 9]


.. code:: ipython3

    >>> print(f"\n{Poly([1, 1, 0, 1], ring=F2) = !s}")
    >>> print(f"{Poly([1, 1, 0, 1], ring=F2).is_irreducible() = }")
    
    >>> print(f"\n{Poly([1, 0, 1], ring=F2) = !s}")
    >>> print(f"{Poly([1, 0, 1], ring=F2).is_irreducible() = }")
    
    >>> print(f"\n{Poly([1, 0, 1]) = !s}  # ring=ZZ")
    >>> print(f"{Poly([1, 0, 1]).is_irreducible() = }")
    
    >>> print(f"\n{Poly([2, 2]) = !s}     # ring=ZZ")
    >>> print(f"{Poly([2, 2]).is_irreducible() = }")
    
    >>> print(f"\n{Poly([-1, 0, 1], ring=QQ) = !s}")
    >>> print(f"{Poly([-1, 0, 1], ring=QQ).is_irreducible() = }")


.. parsed-literal::

    
    Poly([1, 1, 0, 1], ring=F2) = 1 + x + x^3
    Poly([1, 1, 0, 1], ring=F2).is_irreducible() = True
    
    Poly([1, 0, 1], ring=F2) = 1 + x^2
    Poly([1, 0, 1], ring=F2).is_irreducible() = False
    
    Poly([1, 0, 1]) = 1 + x^2  # ring=ZZ
    Poly([1, 0, 1]).is_irreducible() = True
    
    Poly([2, 2]) = 2 + 2*x     # ring=ZZ
    Poly([2, 2]).is_irreducible() = False
    
    Poly([-1, 0, 1], ring=QQ) = -1 + x^2
    Poly([-1, 0, 1], ring=QQ).is_irreducible() = False


Quotient rings
~~~~~~~~~~~~~~

For a polynomial ``f`` over a finite commutative ring :math:`R` with
identity, ``f.quotient_ring()`` produces the finalg algebra
:math:`R[x]/(f)`. Its elements are the residues, the polynomials of
degree below that of ``f``, named by their text with the variable
written as ``a`` (so that ``x`` is still free for polynomials *over* the
new ring). It is a ``Field`` if :math:`R` is a field and ``f`` is
irreducible, and a ``Ring`` otherwise.

For example, recall that…

.. code:: ipython3

    >>> F2.algebra




.. parsed-literal::

    Field(
    'Z2',
    'Autogenerated field of integers mod 2',
    ('0', '1'),
    [[0, 1], [1, 0]],
    [[0, 0], [0, 1]]
    )



So, then…

.. code:: ipython3

    >>> K = Poly([1, 1, 1], ring=F2).quotient_ring()       # F2[x]/(x^2 + x + 1)
    >>> K




.. parsed-literal::

    Field(
    'Z2[x]/(1+x+x^2)',
    'The residues of polynomials over Z2 modulo 1 + x + x^2',
    ('0', '1', 'a', '1+a'),
    [[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]],
    [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
    )



.. code:: ipython3

    >>> R = Poly([1, 0, 1], ring=F2).quotient_ring()
    >>> R




.. parsed-literal::

    Ring(
    'Z2[x]/(1+x^2)',
    'The residues of polynomials over Z2 modulo 1 + x^2',
    ('0', '1', 'a', '1+a'),
    [[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]],
    [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 3, 0]]
    )



.. code:: ipython3

    >>> print(f"{R.zero_divisors() = }")


.. parsed-literal::

    R.zero_divisors() = ['1+a']


Finite fields: ``galois_field``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``galois_field(p, n)`` produces the *Galois Field*,
:math:`\text{GF}(p^n)`, the unique finite field containing :math:`p^n`
elements, as a finalg ``Field``, from the first monic irreducible
polynomial of degree ``n`` over :math:`\mathbb{Z}_p` found by
``find_irreducible``.

Building the operation tables takes time that grows quickly with the
order, so there is a default limit of 256 elements (``max_order``).

The Galois Field :math:`\text{GF}(2^3)`
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Because :math:`8` is not a prime number, :math:`\text{GF}(2^3)` cannot
be constructed using ordinary integer arithmetic modulo 8.

Instead, :math:`\text{GF}(2^3)` is built as a *quotient ring* of
polynomials over :math:`\mathbb{F}_{2}`

:math:`\text{GF}(2^{3}) \cong \mathbb{F}_2[x]/p(x)` where :math:`p(x)`
is an irreducible polynomial of degree :math:`3` over
:math:`\mathbb{F}_{2}`.

Over :math:`\mathbb{F}_{2}`, there are exactly two irreducible
polynomials of degree 3:

- :math:`p(x) = x^3 + x + 1`
- :math:`p(x) = x^3 + x^2 + 1`

Both produce isomorphic fields.

.. code:: ipython3

    >>> from finalg.poly import galois_field, find_irreducible
    >>> 
    >>> GF8 = galois_field(2, 3)  # GF(2^3)
    >>> GF8.about(max_size=2)  # small size to suppress table output


.. parsed-literal::

    
    ** Field **
    Name: Z2[x]/(1+x+x^3)
    Instance ID: 5236328784
    Description: The residues of polynomials over Z2 modulo 1 + x + x^3
    Order: 8
    Identity: '0'
    Commutative? Yes
    Cyclic?: Yes
    Generators: ['a^2', '1+a', '1+a^2', '1+a+a^2', 'a+a^2', 'a']
    Elements:
       Index   Name   Inverse  Order
          0     '0'     '0'       1
          1     '1'     '1'       2
          2     'a'     'a'       2
          3   '1+a'   '1+a'       2
          4   'a^2'   'a^2'       2
          5 '1+a^2' '1+a^2'       2
          6 'a+a^2' 'a+a^2'       2
          7 '1+a+a^2' '1+a+a^2'       2
    Field order is 8 > 2, so no table is printed.
    Mult. Identity: '1'
    Mult. Commutative? Yes
    Zero Divisors: None
    Field order is 8 > 2, so the mult. table is not printed.


The calculation below shows that, in :math:`\text{GF}(2^3)`,
:math:`a^3 = 1 + a`, which means that
:math:`a(a + a^2) = a^2 + a^3 = 1 + a + a^2`.

.. code:: ipython3

    >>> with fg.InfixNotation(GF8) as f:
    >>>     print(f"{f['a']**3 = }")
    >>>     print(f"{f['a'] * f['a+a^2'] = }")


.. parsed-literal::

    f['a']**3 = 1+a
    f['a'] * f['a+a^2'] = 1+a+a^2


The Galois Field :math:`\text{GF}(3^2)`
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code:: ipython3

    >>> GF9 = galois_field(3, 2)  # GF(3^2)
    >>> GF9.about(max_size=2)  # small size suppresses table printout


.. parsed-literal::

    
    ** Field **
    Name: Z3[x]/(1+x^2)
    Instance ID: 5235492816
    Description: The residues of polynomials over Z3 modulo 1 + x^2
    Order: 9
    Identity: '0'
    Commutative? Yes
    Cyclic?: Yes
    Generators: ['1+a', '2+a', '2+2*a', '1+2*a', 'a', '2*a']
    Elements:
       Index   Name   Inverse  Order
          0     '0'     '0'       1
          1     '1'     '2'       3
          2     '2'     '1'       3
          3     'a'   '2*a'       3
          4   '1+a' '2+2*a'       3
          5   '2+a' '1+2*a'       3
          6   '2*a'     'a'       3
          7 '1+2*a'   '2+a'       3
          8 '2+2*a'   '1+a'       3
    Field order is 9 > 2, so no table is printed.
    Mult. Identity: '1'
    Mult. Commutative? Yes
    Zero Divisors: None
    Field order is 9 > 2, so the mult. table is not printed.


.. code:: ipython3

    >>> with fg.InfixNotation(GF9) as f:
    >>>     print(f"{f['a'] ** (9-1) = }")
    >>>     print(f"{(f['a'] + f['a'] + f['a']).name == GF9.zero = }")  # ==> characteristic 3


.. parsed-literal::

    f['a'] ** (9-1) = 1
    (f['a'] + f['a'] + f['a']).name == GF9.zero = True


If the ``finalg`` field is wrapped in a ``FinalgRing``, then elements
will be instances of ``Element``, instead of strings, and the
characteristic calculation, shown above, can be performed as follows:

.. code:: ipython3

    >>> G = FinalgRing(GF9)  # Wrap GF9 so elements are `Elements` instead of strings.
    >>> G.int_multiple(3, G.one) == G.zero  # G.one added to itself 3 times




.. parsed-literal::

    True



Different irreducible polynomials give **isomorphic** fields, which
finalg can confirm with ``fast_isomorphic``:

.. code:: ipython3

    >>> F3 = FinalgRing(generate_algebra_mod_n(3))
    >>> QringA = Poly([1, 0, 1], ring=F3).quotient_ring()
    >>> QringB = Poly([2, 1, 1], ring=F3).quotient_ring()
    >>> print(F"{QringA.name = }")
    >>> print(F"{QringB.name = }")
    >>> print(f"{bool(QringA.fast_isomorphic(QringB)) = }")


.. parsed-literal::

    QringA.name = 'Z3[x]/(1+x^2)'
    QringB.name = 'Z3[x]/(2+x+x^2)'
    bool(QringA.fast_isomorphic(QringB)) = True


And polynomials over the new field are polynomials like any others.
:math:`x^2 + x + 1`, irreducible over :math:`\mathbb{F}_2`, splits into
linear factors over :math:`\mathbb{F}_4`:

.. code:: ipython3

    >>> GF4 = FinalgRing(galois_field(2, 2))
    >>> p = Poly([1, 1, 1], ring=GF4)
    >>> print(f"{p = } = {p!s}")
    >>> print(f"{p.is_irreducible() = }")
    >>> print(f"{[r.name for r in p.roots()] = }")


.. parsed-literal::

    p = Poly(['1', '1', '1'], ring=FinalgRing(<Z2[x]/(1+x+x^2)>)) = 1 + x + x^2
    p.is_irreducible() = False
    [r.name for r in p.roots()] = ['a', '1+a']


.. code:: ipython3

    >>> print(f"{p == Poly.from_roots(p.roots(), ring=GF4) = }")  # Round Trip


.. parsed-literal::

    p == Poly.from_roots(p.roots(), ring=GF4) = True


.. code:: ipython3

    >>> w = GF4.coerce('a')
    >>> print(p.gcd(Poly([w, 1], ring=GF4)))


.. parsed-literal::

    a + x


Summary and Limits
------------------

What works over which rings (``ZZ``, ``QQ``, ``RR``; a *finite ring* is
any finite finalg ring, and a *finite field* a finalg ``Field``; the
Gaussian and hypercomplex rings need the optional packages):

- **Arithmetic, evaluation, ``derivative``, text and LaTeX:** every
  ring.
- **``divmod``** (the leading coefficient of the divisor must be a
  unit): every ring, with the caveat that ``RR`` rounds.
- **``from_roots``:** every ring with an identity.
- **``gcd``:** ``ZZ``, ``QQ``, ``QI`` and finite fields.
- **``xgcd``, ``lcm``:** ``QQ``, ``QI`` and finite fields.
- **``roots``** (exact): ``ZZ``, ``QQ`` and finite rings.
- **``numeric_roots``:** ``ZZ``, ``QQ``, ``RR``, ``ZI``, ``QI``.
- **``is_irreducible``:** ``ZZ``, ``QQ``, ``QI`` and finite fields.
- **``quotient_ring``:** finite commutative rings with an identity.
  **``galois_field``:** prime powers.

Things to keep in mind:

- ``gcd``, ``xgcd``, ``lcm``, ``monic``, root multiplicities and
  quotient rings need a **commutative** ring. Arithmetic, evaluation,
  the derivative and ``divmod`` (on either side) also work over
  noncommutative rings.
- Over ``RR``, rounding means identities like :math:`p = qd + r` hold
  only approximately, and exact zero tests are not meaningful, which is
  why gcd refuses it.
- Rings without a multiplicative identity can be used, but there is no
  ``x`` (the variable needs ``1``), so ``Poly.variable``, ``from_roots``
  and quotient rings are not available over them.
- ``Poly.from_roots`` and ``roots`` use the coefficient ring’s own
  elements, so roots over ``ZZ`` are ints, over ``QQ`` are
  ``Fraction``\ s and over a finalg ring are finalg elements.

Not (yet) implemented: factorization into irreducibles, exact roots and
gcd over ``ZI``, Conway polynomials for the standard presentation of
finite fields, and multivariate polynomials.

The next chapter shows how to move polynomials to and from NumPy and
SymPy, and how to use the optional packages ``gint`` (Gaussian integers)
and ``hyprat`` (quaternions and other hypercomplex numbers).
