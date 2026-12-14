Polynomials: NumPy, SymPy, and Optional Packages
================================================

This chapter continues the previous one. It shows how to move a
polynomial to and from **NumPy** and **SymPy** (both are dependencies of
finalg), and how to use polynomials over the Gaussian integers (package
``gint``) and over quaternions and other hypercomplex numbers (package
``hyprat``). Both of these packages are optional. The last two sections
of this chapter need them:

::

   pip install "git+https://github.com/alreich/gaussian-integers" "git+https://github.com/alreich/hyper_rationals"

(The name ``gint`` on PyPI belongs to an unrelated package, so install
it from GitHub, as above.) finalg imports ``gint`` and ``hyprat`` only
when one of their rings is used.

.. code:: ipython3

    import numpy as np
    import sympy
    from fractions import Fraction
    from finalg import generate_algebra_mod_n
    from finalg.poly import Poly, ZZ, QQ, RR, FinalgRing


.. parsed-literal::

    Finite Algebras:
      To see a listing of built-in example algebras, run finalg.examples.about()
      To retrieve an example algebra, use finalg.examples[INDEX]
    


NumPy
-----

NumPy polynomials are numeric, so only the numeric rings convert:
``ZZ``, ``QQ``, ``RR``, and the Gaussian rings ``ZI`` and ``QI``.
``p.to_numpy(kind)`` gives a ``numpy.polynomial.Polynomial`` (the
default), a ``numpy.poly1d``, or just the array of coefficients. NumPy’s
``Polynomial`` and the array list the coefficients in **ascending**
order, like finalg; ``poly1d`` lists them in **descending** order, which
is NumPy’s own convention.

.. code:: ipython3

    p = Poly([1, -3, 0, 2], var="t")
    print(repr(p.to_numpy()))
    print(p.to_numpy("array"), "|", p.to_numpy("array").dtype)
    print(p.to_numpy("poly1d").coeffs)


.. parsed-literal::

    Polynomial([ 1., -3.,  0.,  2.], domain=[-1.,  1.], window=[-1.,  1.], symbol='t')
    [ 1. -3.  0.  2.] | float64
    [ 2.  0. -3.  1.]


Coefficients become ``float64`` (or ``complex128`` for the Gaussian
rings). That is exact only for numbers that a float can hold, so an
integer larger than :math:`2^{53}` is refused unless you ask for
something else. With ``dtype=object`` the exact Python values are kept
(NumPy’s polynomials, and many of its operations, accept object arrays).

.. code:: ipython3

    big = Poly([2 ** 60 + 1, 1])
    try:
        big.to_numpy()
    except ValueError as e:
        print("ValueError:", e)
    print(big.to_numpy(dtype=object).coef)
    print(Poly([Fraction(1, 3), Fraction(1, 7)], ring=QQ).to_numpy(dtype=object).coef)


.. parsed-literal::

    ValueError: An integer coefficient is too large for a float; give dtype=object to keep it exact
    [1152921504606846977 1]
    [Fraction(1, 3) Fraction(1, 7)]


``Poly.from_numpy`` accepts a ``Polynomial``, a ``poly1d``, or an array
or list of coefficients in ascending order. The ring is ``ZZ`` for
integer arrays and ``RR`` for float arrays. Give ``ring=`` to say what
you mean, and the numbers must then fit that ring **exactly**:

.. code:: ipython3

    print(repr(Poly.from_numpy(np.array([1, 2, 3]))), repr(Poly.from_numpy(np.array([1.0, 2.0, 3.0]))))
    print(Poly.from_numpy(np.poly1d([2, 0, -3, 1])))                         # descending order, as poly1d is
    print(Poly.from_numpy(np.polynomial.Polynomial([1.0, 2.0]), ring=ZZ))     # 1.0 and 2.0 are integers
    print(Poly.from_numpy([0.5, 2.0], ring=QQ))
    try:
        Poly.from_numpy([0.5, 2.0], ring=ZZ)
    except ValueError as e:
        print("ValueError:", e)


.. parsed-literal::

    Poly([1, 2, 3]) Poly([1.0, 2.0, 3.0], ring=RR)
    1 - 3*x + 2*x^3
    1 + 2*x
    (1/2) + 2*x
    ValueError: 0.5 is not an integer


A NumPy ``Polynomial`` that has been rescaled (its ``domain`` differs
from its ``window``, as happens with ``Polynomial.fit``) has
coefficients in a *different variable*, so it is refused; ``convert()``
puts it into the plain form. Other bases, such as Chebyshev, must be
converted to the power basis first:

.. code:: ipython3

    fit = np.polynomial.Polynomial.fit([0, 1, 2, 3], [1, 3, 11, 25], 2)
    print(fit.domain, fit.window)
    try:
        Poly.from_numpy(fit)
    except ValueError as e:
        print("ValueError:", str(e)[:90], "...")
    print(Poly.from_numpy(fit.convert()))        # approximately 1 - x + 3x^2
    
    cheb = np.polynomial.Chebyshev([1, 2, 3])    # 1 + 2 T1(x) + 3 T2(x)
    print(Poly.from_numpy(cheb.convert(kind=np.polynomial.Polynomial), ring=QQ))


.. parsed-literal::

    [0. 3.] [-1.  1.]
    ValueError: The domain [0. 3.] differs from the window [-1.  1.], so the coefficients are those of a r ...
    0.999999999999992 - 0.9999999999999916*x + 2.9999999999999982*x^2
    -2 + 2*x + 6*x^2


Floats into rationals
~~~~~~~~~~~~~~~~~~~~~

A float converts to a ``Fraction`` **exactly**, which exposes its binary
rounding: 0.1 is not 1/10. If you want the nearest simple fraction, give
``max_denominator``, which applies ``Fraction.limit_denominator`` to
each float. It only applies to floats going into ``QQ`` (or ``QI``).

.. code:: ipython3

    print(Poly.from_numpy([0.1, 0.25], ring=QQ))
    print(Poly.from_numpy([0.1, 0.25], ring=QQ, max_denominator=100))
    print(Poly.from_numpy([1/3, 0.75], ring=QQ, max_denominator=10))


.. parsed-literal::

    (3602879701896397/36028797018963968) + (1/4)*x
    (1/10) + (1/4)*x
    (1/3) + (3/4)*x


SymPy
-----

``p.to_sympy()`` gives a ``sympy.Poly`` over the matching **SymPy
domain**: ``ZZ`` gives ``ZZ``, ``QQ`` gives ``QQ``, ``RR`` gives ``RR``,
and a finalg ring that is the integers modulo a prime :math:`p` gives
``GF(p)``. Any finalg ring with an identity and a prime number :math:`p`
of elements *is* :math:`\mathbb{Z}_p` (its identity generates it),
however its elements are named, so it converts. Other finalg rings have
no SymPy domain.

.. code:: ipython3

    f = Poly([-1, 0, 0, 0, 1])                  # x^4 - 1
    sf = f.to_sympy()
    print(sf, "|", sf.get_domain())
    F5 = FinalgRing(generate_algebra_mod_n(5))
    g = Poly([-1, 0, 0, 0, 1], ring=F5)
    print(g.to_sympy(), "|", g.to_sympy().get_domain())      # coefficients shown in the symmetric range -2..2


.. parsed-literal::

    Poly(x**4 - 1, x, domain='ZZ') | ZZ
    Poly(x**4 - 1, x, modulus=5) | GF(5)


``Poly.from_sympy`` reads a ``sympy.Poly``, or an expression in a single
symbol. The ring follows the SymPy domain, or you can choose it with
``ring=``. For example, SymPy can **factor** a polynomial, and the
factors come straight back into finalg:

.. code:: ipython3

    constant, factors = sympy.factor_list(sf)
    print(constant, [(Poly.from_sympy(h), m) for h, m in factors])
    product = Poly([constant])
    for h, m in factors:
        product = product * Poly.from_sympy(h) ** m
    print(product == f)


.. parsed-literal::

    1 [(Poly([-1, 1]), 1), (Poly([1, 1]), 1), (Poly([1, 0, 1]), 1)]
    True


.. code:: ipython3

    t = sympy.Symbol("t")
    print(Poly.from_sympy(t ** 2 / 2 + 3 * t - 1))          # rational coefficients: ring QQ, variable t
    print(repr(Poly.from_sympy(t ** 2 + 3)))                  # integer coefficients: ring ZZ
    print(repr(Poly.from_sympy(t ** 2 + 3, ring=QQ)))         # the same numbers, but in QQ
    print(Poly.from_sympy(sympy.Poly(7 * t + 2, t, modulus=5)).ring)   # a finite field, made for you


.. parsed-literal::

    -1 + 3*t + (1/2)*t^2
    Poly([3, 0, 1], var='t')
    Poly([Fraction(3, 1), Fraction(0, 1), Fraction(1, 1)], ring=QQ, var='t')
    FinalgRing(<F5>)


A number that does not belong to the ring you ask for is an error, not a
rounding:

.. code:: ipython3

    try:
        Poly.from_sympy(t / 2 + 1, ring=ZZ)
    except ValueError as e:
        print("ValueError:", e)
    x = sympy.Symbol("x")
    print(Poly.from_sympy(sympy.Poly(0.1 * x + 0.5, x), ring=QQ, max_denominator=100))


.. parsed-literal::

    ValueError: 1/2 is not an integer
    (1/2) + (1/10)*x


What does not convert
~~~~~~~~~~~~~~~~~~~~~

Rings with no NumPy or SymPy counterpart raise ``TypeError`` rather than
being approximated: a finalg ring that is not a prime field (here
:math:`\mathbb{Z}_6`, which has zero divisors), and the hypercomplex
rings of ``hyprat``.

.. code:: ipython3

    Z6 = FinalgRing(generate_algebra_mod_n(6))
    try:
        Poly([1, 1], ring=Z6).to_sympy()
    except TypeError as e:
        print("TypeError:", e)
    try:
        Poly([1, 1], ring=Z6).to_numpy()
    except TypeError as e:
        print("TypeError:", e)


.. parsed-literal::

    TypeError: FinalgRing(<R6>) has no SymPy domain (only ZZ, QQ, RR, ZI, QI and finalg rings that are Z_p for a prime p do)
    TypeError: NumPy polynomials need numeric coefficients (ZZ, QQ, RR, ZI or QI), not those of FinalgRing(<R6>)


Gaussian Integers and Rationals (``gint``)
------------------------------------------

With the package
```gint`` <https://github.com/alreich/gaussian-integers>`__,
coefficients can be Gaussian integers (``Zi``, ring ``ZI``) or Gaussian
rationals (``Qi``, ring ``QI``). The ring is inferred from the
coefficients, and, as with ``Fraction``, ``QI`` is a field and ``ZI`` is
not.

.. code:: ipython3

    from gint import Zi, Qi
    from finalg.poly import ZI, QI
    i = Zi(0, 1)
    a = Poly([Zi(1, 2), 3, i])
    print(a, "|", a.ring, "|", a ** 2)
    print(a(i), "|", Poly([i, 1]) * Poly([-i, 1]))                   # (x + i)(x - i) = x^2 + 1


.. parsed-literal::

    (1+2j) + 3*x + (1j)*x^2 | ZI | (-3+4j) + (6+12j)*x + (5+2j)*x^2 + (6j)*x^3 + (-1)*x^4
    (1+4j) | 1 + x^2


Division needs the leading coefficient of the divisor to be a unit. The
units of ``ZI`` are :math:`\pm 1, \pm i`, and ``ZI.inverse`` finds them;
over ``QI`` every nonzero element is a unit:

.. code:: ipython3

    print([ZI.inverse(z) for z in (Zi(2), Zi(0, 1), Zi(1, 1), Zi(0))])      # None means "not a unit"
    print(*divmod(Poly([1, 2, 3], ring=ZI), Poly([i, 1], ring=ZI)), sep="   remainder: ")
    print(*divmod(Poly([1, 2, 3], ring=QI), Poly([Qi(1, 1), 2], ring=QI)), sep="   remainder: ")


.. parsed-literal::

    [None, Zi(0, -1), None, None]
    (2-3j) + 3*x   remainder: (-2-2j)
    (1/4-3/4j) + (3/2)*x   remainder: (0+1/2j)


Over the field ``QI``, gcd, ``xgcd``, ``lcm`` and ``is_irreducible``
work. The polynomial :math:`x^2 + 1` is irreducible over the rationals,
but splits over the Gaussian rationals:

.. code:: ipython3

    q = Poly([1, 0, 1], ring=QI)
    print(q.is_irreducible(), "|", Poly([1, 0, 1], ring=QQ).is_irreducible())
    print(q.gcd(Poly([i, 1], ring=QI)))                                  # x + i divides x^2 + 1
    print(Poly([-2, 0, 1], ring=QI).is_irreducible())                    # x^2 - 2 is still irreducible over Q(i)


.. parsed-literal::

    False | True
    (1j) + x
    True


Gaussian polynomials convert to NumPy (as ``complex128``) and to SymPy
(the domains ``ZZ_I`` and ``QQ_I``):

.. code:: ipython3

    print(a.to_numpy("array"))
    sa = a.to_sympy()
    print(sa, "|", sa.get_domain())
    print(Poly.from_sympy(sa) == a, "|", np.round(Poly([5, 2, 1]).numeric_roots(), 6))


.. parsed-literal::

    [1.+2.j 3.+0.j 0.+1.j]
    Poly(I*x**2 + 3*x + 1 + 2*I, x, domain='ZZ_I') | ZZ_I
    True | [-1.-2.j -1.+2.j]


Quaternions and Other Hypercomplex Numbers (``hyprat``)
-------------------------------------------------------

The package ```hyprat`` <https://github.com/alreich/hyper_rationals>`__
provides exact rational **hypercomplex numbers**: complex numbers,
quaternions, octonions, and so on, built by the Cayley–Dickson
construction, along with the Hurwitz integers (``Hu``). In finalg,
``HyRing(signs)`` is the ring of ``Hy`` numbers of a given kind
(``signs=(-1, -1)`` is the quaternions, ``(-1,)`` the complex numbers,
``(1,)`` the split-complex numbers), and ``HU`` is the ring of Hurwitz
integers.

Quaternions are **noncommutative**, so left and right division differ.

.. code:: ipython3

    from hyprat import Hy, Hu
    from finalg.poly import HyRing, HU
    H = HyRing((-1, -1))                                  # quaternions
    qi, qj, qk = (Hy.from_array(v) for v in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]))
    print(qi * qj, "|", qj * qi)                          # ij = k, but ji = -k
    
    p = Poly([qi, qj, 1], ring=H)                         # i + jx + x^2
    d = Poly([qj, qi], ring=H)                            # j + ix
    print(p, "|", d)
    right = p.divmod(d)                                   # p = q*d + r
    left = p.divmod(d, side="left")                       # p = d*q + r
    print("right:", *right, sep="   ")
    print("left: ", *left, sep="   ")
    print(right[0] * d + right[1] == p, d * left[0] + left[1] == p)


.. parsed-literal::

    (k) | (-k)
    (i) + (j)*x + x^2 | (j) + (i)*x
    right:   (-j+k) + (-i)*x   (-1+2i)
    left:    (-j-k) + (-i)*x   (-1+2i)
    True True


Division by a polynomial needs an invertible leading coefficient.
``H.inverse(a)`` is the quaternion inverse, and ``H.is_unit(a)`` says
whether there is one. (Be careful not to confuse this with the method
``Hy.is_unit()``, which asks something else: whether a number is a
*basis unit* such as :math:`i`, not whether it is invertible.)

.. code:: ipython3

    a = Hy.from_array([1, 2, 3, 4])
    print(a.is_unit(), H.is_unit(a), H.inverse(a), a * H.inverse(a) == H.one)


.. parsed-literal::

    False True (1/30-1/15i-1/10j-2/15k) True


Evaluation takes the coefficients on the left by default. For
``from_roots`` that means that, over a noncommutative ring, only the
last root is guaranteed to be a root:

.. code:: ipython3

    f = Poly.from_roots([qi, qj], ring=H)                 # (x - i)(x - j)
    print(f)
    print(f.evaluate(qj), "|", f.evaluate(qi))           # j is a root; i is not


.. parsed-literal::

    (k) + (-i-j)*x + x^2
    (0) | (2k)


In the split-complex numbers, :math:`(1 + j)(1 - j) = 0`, so there are
**zero divisors**: nonzero numbers that are not invertible. Division by
a polynomial with such a leading coefficient is refused:

.. code:: ipython3

    S = HyRing((1,))
    zd = Hy.parse("1+j", signs=(1,))
    print(S.is_unit(zd), "|", S.inverse(zd), "|", S.is_unit(Hy.parse("2", signs=(1,))))
    try:
        Poly([1, 1, 1], ring=S) // Poly([1, zd], ring=S)
    except ValueError as e:
        print("ValueError:", e)


.. parsed-literal::

    False | None | True
    ValueError: Cannot divide: the leading coefficient (1+j) of the divisor is not a unit of HyRing(signs=(1,))


The **Hurwitz integers** ``Hu`` are the quaternions whose coordinates
are all integers or all halves of odd integers. They form a ring with 24
units (the numbers of norm 1), which ``HU.inverse`` finds as conjugates:

.. code:: ipython3

    half = Hu(Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2))
    print(HU.inverse(Hu(0, 1, 0, 0)), "|", HU.inverse(half), "|", HU.inverse(Hu(1, 1, 0, 0)))
    r = Poly([Hu(1, 0, 0, 0), Hu(0, 1, 0, 0), half], ring=HU)
    print(r)
    print(*divmod(r, Poly([half, 1], ring=HU)), sep="   remainder: ")


.. parsed-literal::

    (-i) | (1/2-1/2i-1/2j-1/2k) | None
    (1) + (i)*x + (1/2+1/2i+1/2j+1/2k)*x^2
    (1/2+1/2i-1/2j-1/2k) + (1/2+1/2i+1/2j+1/2k)*x   remainder: (1/2-1/2i+1/2j-1/2k)


Polynomials over these rings convert to neither NumPy nor SymPy, since
neither has a corresponding number system, but they can be pickled and
copied, like every other polynomial.
