"""Tests for the conversion of polynomials to and from NumPy and SymPy."""

import random
from fractions import Fraction

import pytest

from finalg import generate_algebra_mod_n, generate_nxn_matrix_algebra, make_finite_algebra
from finalg.poly import QI, QQ, RR, ZI, ZZ, FinalgRing, Poly

np = pytest.importorskip("numpy")
sympy = pytest.importorskip("sympy")

F = Fraction


def _has(package, attribute):
    try:
        module = __import__(package)
    except ImportError:
        return False
    return hasattr(module, attribute)  # PyPI has an unrelated package named gint


needs_gint = pytest.mark.skipif(not _has("gint", "Zi"), reason="gaussian-integers not installed")


def _matrices():
    return FinalgRing(generate_nxn_matrix_algebra(generate_algebra_mod_n(2))[0])


def _zp(p):
    return FinalgRing(generate_algebra_mod_n(p))


def _random_poly(ring, make, rng, max_degree=6):
    return Poly({rng.randint(0, max_degree): make(rng) for _ in range(rng.randint(0, 5))}, ring=ring)


def _trimmed(numpy_poly):
    """The coefficients of a numpy Polynomial without the trailing zeros (but never empty)"""
    coefficients = np.trim_zeros(numpy_poly.coef, "b")
    return coefficients if len(coefficients) else np.array([0.0])


def _ints(rng):
    return rng.randint(-9, 9)


def _fractions(rng):
    return F(rng.randint(-9, 9), rng.randint(1, 6))


def _field_element(ring):
    return lambda rng: rng.choice(ring.elements)


# ---------------- NumPy ----------------

def test_to_numpy_kinds_and_order():
    p = Poly([1, -2, 0, 5], var="t")
    poly = p.to_numpy()
    assert isinstance(poly, np.polynomial.Polynomial) and poly.symbol == "t"
    assert list(poly.coef) == [1.0, -2.0, 0.0, 5.0]
    assert list(p.to_numpy("array")) == [1.0, -2.0, 0.0, 5.0]
    assert list(p.to_numpy("poly1d").coeffs) == [5.0, 0.0, -2.0, 1.0]     # descending
    assert p.to_numpy("array").dtype == np.float64
    assert list(Poly([]).to_numpy("array")) == [0.0] and list(Poly([4]).to_numpy("array")) == [4.0]
    with pytest.raises(ValueError):
        p.to_numpy("matrix")


@pytest.mark.parametrize("ring,make", [(ZZ, _ints), (QQ, _fractions)])
def test_numpy_arithmetic_agrees(ring, make):
    rng = random.Random(4)
    for _ in range(30):
        p, q = _random_poly(ring, make, rng), _random_poly(ring, make, rng)
        x = rng.randint(-3, 3)
        assert np.isclose(p.to_numpy()(x), float(p(x)), rtol=1e-9, atol=1e-9)
        for result, expected in [(p + q, p.to_numpy() + q.to_numpy()),
                                 (p * q, p.to_numpy() * q.to_numpy()),
                                 (p.derivative(), p.to_numpy().deriv())]:
            assert np.allclose(result.to_numpy("array"), _trimmed(expected))


def test_numpy_roundtrips_and_default_rings():
    p = Poly([1, -2, 0, 5])
    assert Poly.from_numpy(p.to_numpy("array").astype(int)) == p                # ints give ZZ
    assert Poly.from_numpy(p.to_numpy("array").astype(int)).ring == ZZ
    assert Poly.from_numpy(p.to_numpy()) == Poly([1.0, -2.0, 0.0, 5.0]) and \
        Poly.from_numpy(p.to_numpy()).ring == RR                                # floats give RR
    assert Poly.from_numpy(p.to_numpy(), ring=ZZ) == p
    assert Poly.from_numpy(p.to_numpy("poly1d")) == Poly([1.0, -2.0, 0.0, 5.0])
    assert Poly.from_numpy(np.poly1d([5, 0, -2, 1])) == p
    assert Poly.from_numpy([3, 4], var="t").var == "t" and Poly.from_numpy([1, 2], var=None).var == "x"
    assert Poly.from_numpy(Poly([1], var="s").to_numpy()).var == "s"
    assert Poly.from_numpy([]) == Poly([]) and Poly.from_numpy(np.array([0.0, 0.0])).is_zero()
    assert Poly.from_numpy(np.array([F(1, 2), F(1, 3)], dtype=object)).ring == QQ    # object arrays


def test_numpy_exact_conversion_rules():
    assert Poly.from_numpy([0.5, 2.0], ring=QQ) == Poly([F(1, 2), 2], ring=QQ)
    assert Poly.from_numpy([0.1], ring=QQ)[0] == F(0.1)                          # exact, not 1/10
    assert Poly.from_numpy([2.0, 3.0], ring=ZZ) == Poly([2, 3])
    assert all(type(c) is int for c in Poly.from_numpy(np.array([2.0, 3.0]), ring=ZZ).coefficients())
    for bad in ([0.5], [float("nan")], [float("inf")]):
        with pytest.raises(ValueError):
            Poly.from_numpy(bad, ring=ZZ)
    for bad in ([float("nan")], [float("inf")]):
        with pytest.raises(ValueError):
            Poly.from_numpy(bad, ring=QQ)
    with pytest.raises(ValueError):
        Poly.from_numpy([[1, 2], [3, 4]])
    with pytest.raises(ValueError):
        Poly.from_numpy([1 + 2j])                                               # needs a ring
    with pytest.raises(ValueError):
        Poly.from_numpy([1 + 2j], ring=RR)
    assert Poly.from_numpy([1 + 0j, 2], ring=RR) == Poly([1.0, 2.0])


def test_numpy_domain_and_other_bases():
    shifted = np.polynomial.Polynomial([1, 2], domain=[0, 1], window=[-1, 1])
    with pytest.raises(ValueError):
        Poly.from_numpy(shifted)
    assert Poly.from_numpy(shifted.convert(domain=[-1, 1])) == Poly.from_numpy(shifted.convert())
    with pytest.raises(TypeError):
        Poly.from_numpy(np.polynomial.Chebyshev([1, 2, 3]))
    assert Poly.from_numpy(np.polynomial.Chebyshev([1, 2, 3]).convert(kind=np.polynomial.Polynomial),
                           ring=QQ) == Poly([-2, 2, 6], ring=QQ)   # 1 + 2*T1 + 3*T2


def test_numpy_large_integers_and_object_dtype():
    big = 2 ** 60 + 1
    p = Poly([big, 1])
    with pytest.raises(ValueError):
        p.to_numpy()
    exact = p.to_numpy(dtype=object)
    assert exact.coef[0] == big and type(exact.coef[0]) is int
    assert Poly.from_numpy(exact, ring=ZZ) == p
    assert Poly([F(1, 3), F(1, 7)], ring=QQ).to_numpy(dtype=object).coef[0] == F(1, 3)
    assert np.allclose(Poly([F(1, 3)], ring=QQ).to_numpy("array"), [1 / 3])
    assert p.to_numpy(dtype=np.float32).coef.dtype == np.float32


def test_numpy_rejects_non_numeric_rings():
    Z4 = _zp(4)
    with pytest.raises(TypeError):
        Poly([1, 2], ring=Z4).to_numpy()
    matrices = _matrices()
    with pytest.raises(TypeError):
        Poly([1], ring=matrices).to_numpy()


@needs_gint
def test_numpy_gaussian():
    import gint
    Zi, Qi = gint.Zi, gint.Qi
    p = Poly([Zi(1, 2), Zi(0, 3), 1])
    array = p.to_numpy("array")
    assert array.dtype == np.complex128 and list(array) == [1 + 2j, 3j, 1]
    assert Poly.from_numpy(array, ring=ZI) == p
    assert Poly.from_numpy(p.to_numpy(), ring=ZI) == p
    assert Poly.from_numpy([0.5 + 0.25j], ring=QI) == Poly([Qi(F(1, 2), F(1, 4))], ring=QI)
    with pytest.raises(ValueError):
        Poly.from_numpy([0.5 + 1j], ring=ZI)
    q = Poly([Qi(F(1, 2), F(1, 4))], ring=QI)
    assert np.allclose(q.to_numpy("array"), [0.5 + 0.25j])
    assert list(p.to_numpy(dtype=object).coef) == [Zi(1, 2), Zi(0, 3), Zi(1)]


# ---------------- SymPy ----------------

def _same(sympy_poly, poly):
    """sympy_poly has the coefficients of poly"""
    return Poly.from_sympy(sympy_poly, ring=poly.ring) == poly


@pytest.mark.parametrize("ring,make", [(ZZ, _ints), (QQ, _fractions)])
def test_sympy_roundtrip_and_arithmetic(ring, make):
    rng = random.Random(9)
    for _ in range(40):
        p, q = _random_poly(ring, make, rng), _random_poly(ring, make, rng)
        sp, sq = p.to_sympy(), q.to_sympy()
        assert sp.get_domain() == (sympy.ZZ if ring == ZZ else sympy.QQ)
        assert Poly.from_sympy(sp) == p
        assert _same(sp + sq, p + q) and _same(sp * sq, p * q) and _same(sp - sq, p - q)
        assert _same(sp ** 3, p ** 3) and _same(sp.diff(), p.derivative())
        assert _same(sp.compose(sq), p(q))
        if ring == QQ and not q.is_zero():
            pq, pr = divmod(p, q)
            sq_, sr = sympy.div(sp, sq)
            assert _same(sq_, pq) and _same(sr, pr)


def test_sympy_division_over_integers_matches_monic_divisors():
    rng = random.Random(2)
    for _ in range(30):
        p = _random_poly(ZZ, _ints, rng)
        d = Poly({0: rng.randint(-5, 5), rng.randint(1, 3): rng.choice([-1, 1])})
        quotient, remainder = divmod(p, d)
        sq, sr = sympy.div(p.to_sympy(), d.to_sympy())
        assert Poly.from_sympy(sq) == quotient and Poly.from_sympy(sr) == remainder


@pytest.mark.parametrize("p", [5, 7, 13])
def test_sympy_prime_fields(p):
    ring = _zp(p)
    rng = random.Random(p)
    for _ in range(25):
        a, b = _random_poly(ring, _field_element(ring), rng), _random_poly(ring, _field_element(ring), rng)
        sa, sb = a.to_sympy(), b.to_sympy()
        assert sa.get_domain().is_FiniteField and sa.get_domain().mod == p
        assert Poly.from_sympy(sa) == a and Poly.from_sympy(sa).ring == ring
        assert _same(sa + sb, a + b) and _same(sa * sb, a * b) and _same(sa.diff(), a.derivative())
        if not b.is_zero():
            sq, sr = sympy.div(sa, sb)
            assert (_same(sq, a // b), _same(sr, a % b)) == (True, True)
    # The values really are the integers mod p, whatever the elements are called
    x = Poly([1, 1], ring=ring)
    assert x.to_sympy().all_coeffs() == [1, 1]
    assert Poly([ring.coerce(-1)], ring=ring).to_sympy().all_coeffs() == [-1]   # symmetric residues


def test_sympy_prime_field_checks():
    ring = _zp(5)
    with pytest.raises(ValueError):
        Poly.from_sympy(sympy.Poly([1, 2], sympy.Symbol("x"), modulus=7), ring=ring)
    with pytest.raises(ValueError):
        Poly.from_sympy(sympy.Poly([sympy.Rational(1, 2), 1], sympy.Symbol("x")), ring=ring)
    assert Poly.from_sympy(sympy.Poly([1, 7], sympy.Symbol("x")), ring=ring) == Poly([2, 1], ring=ring)


def _z5_other_names(multiplication):
    """Z_5 with elements named a..e, or (zero multiplication) a ring of 5 elements without identity."""
    names = list("abcde")
    add = [[(i + j) % 5 for j in range(5)] for i in range(5)]
    mult = [[(i * j) % 5 if multiplication else 0 for j in range(5)] for i in range(5)]
    return FinalgRing(make_finite_algebra("Z5-" + str(multiplication), "five elements", names, add, mult))


def test_sympy_prime_order_rings_by_their_identity():
    ring = _z5_other_names(True)
    p = Poly(["b", "c", "e"], ring=ring)                       # 1 + 2*x + 4*x^2
    assert p.to_sympy().all_coeffs() == [-1, 2, 1] and Poly.from_sympy(p.to_sympy(), ring=ring) == p
    # An order-5 ring without identity is not Z_5
    with pytest.raises(TypeError):
        Poly(["b", "c"], ring=_z5_other_names(False)).to_sympy()


def test_sympy_rings_without_a_domain():
    for ring in (_zp(4), _zp(6), _matrices()):
        with pytest.raises(TypeError):
            Poly([1], ring=ring).to_sympy()
    with pytest.raises(TypeError):
        Poly.from_sympy(sympy.Poly(sympy.Symbol("x") ** 2 + sympy.Symbol("y"), sympy.Symbol("x"),
                                   domain=sympy.EX))


def test_sympy_expressions_symbols_and_rings():
    x, t, y = sympy.symbols("x t y")
    assert Poly.from_sympy(t ** 2 + 3 * t - 4) == Poly([-4, 3, 1], var="t")
    assert Poly.from_sympy(t ** 2 + 1, var="s").var == "s"
    assert Poly.from_sympy(x ** 2 / 2 + 1) == Poly([1, 0, F(1, 2)], ring=QQ)
    assert Poly([1, 2]).to_sympy("u").gens == (sympy.Symbol("u"),)
    assert Poly([1, 2], var="t").to_sympy().gens == (t,) and Poly([1, 2]).to_sympy(y).gens == (y,)
    assert Poly.from_sympy(sympy.Poly(x ** 2 + 1, x), ring=QQ).ring == QQ
    assert Poly.from_sympy(sympy.Poly(x ** 2 + 1, x), ring=RR) == Poly([1.0, 0.0, 1.0])
    with pytest.raises(ValueError):
        Poly.from_sympy(sympy.Poly(x / 2 + 1, x, domain="QQ"), ring=ZZ)
    with pytest.raises(ValueError):
        Poly.from_sympy(x * y + 1)                                              # two symbols
    assert Poly.from_sympy(sympy.Poly(x ** 2 * 3 + 2.5, x)) == Poly([2.5, 0.0, 3.0])


def test_sympy_zero_and_sparse_polynomials():
    assert Poly([]).to_sympy().is_zero and Poly.from_sympy(Poly([]).to_sympy()).is_zero()
    sparse = Poly({0: 1, 50: 3})
    assert Poly.from_sympy(sparse.to_sympy()) == sparse and sparse.to_sympy().degree() == 50
    assert Poly.from_sympy(sympy.Poly(0, sympy.Symbol("x"), modulus=5)).is_zero()


def test_sympy_floats():
    p = Poly([0.5, -2.25, 3.0])
    sp = p.to_sympy()
    assert sp.get_domain() == sympy.RR and Poly.from_sympy(sp) == p and Poly.from_sympy(sp).ring == RR


@needs_gint
def test_sympy_gaussian():
    import gint
    Zi, Qi = gint.Zi, gint.Qi
    rng = random.Random(6)
    for ring, make, domain in [(ZI, lambda r: Zi(r.randint(-4, 4), r.randint(-4, 4)), sympy.ZZ_I),
                               (QI, lambda r: Qi(F(r.randint(-4, 4), r.randint(1, 3)),
                                                 F(r.randint(-4, 4), r.randint(1, 3))), sympy.QQ_I)]:
        for _ in range(25):
            p, q = _random_poly(ring, make, rng), _random_poly(ring, make, rng)
            sp, sq = p.to_sympy(), q.to_sympy()
            assert sp.get_domain() == domain
            assert Poly.from_sympy(sp) == p and Poly.from_sympy(sp).ring == ring
            assert _same(sp * sq, p * q) and _same(sp + sq, p + q) and _same(sp.diff(), p.derivative())
    # The imaginary unit is read back, and plain integers fit ZI as well
    x = sympy.Symbol("x")
    assert Poly.from_sympy(sympy.Poly(x ** 2 + sympy.I * 3, x, domain="ZZ_I")) == Poly([Zi(0, 3), 0, 1], ring=ZI)
    assert Poly.from_sympy(sympy.Poly(x + 1, x), ring=ZI) == Poly([1, 1], ring=ZI)
    assert Poly.from_sympy(sympy.Poly(x / 2 + 1, x), ring=QI) == Poly([1, Qi(F(1, 2))], ring=QI)
    with pytest.raises(ValueError):
        Poly.from_sympy(sympy.Poly(x / 2 + 1, x), ring=ZI)
    with pytest.raises(ValueError):
        Poly.from_sympy(sympy.Poly(x + sympy.I, x, domain="ZZ_I"), ring=ZZ)
    assert Poly.from_sympy(sympy.Poly(x + sympy.I, x, domain="ZZ_I"), ring=QI)[0] == Qi(0, 1)


def test_conversion_does_not_change_the_polynomial():
    p = Poly([1, 2, 3])
    p.to_sympy(), p.to_numpy()
    assert p == Poly([1, 2, 3]) and p.ring == ZZ


def test_max_denominator_limits_float_denominators():
    values = [0.1, 1 / 3, 0.75, 2.0]
    exact = Poly.from_numpy(values, ring=QQ)
    assert exact[0] == F(0.1) and exact[0].denominator == 36028797018963968
    limited = Poly.from_numpy(values, ring=QQ, max_denominator=1000)
    assert limited == Poly([F(1, 10), F(1, 3), F(3, 4), 2], ring=QQ)
    assert Poly.from_numpy(values, ring=QQ, max_denominator=3)[0] == F(0)       # nearest with denominator <= 3
    # Only floats are limited; integers and Fractions are exact
    mixed = np.array([F(1, 7), 3], dtype=object)
    assert Poly.from_numpy(mixed, ring=QQ, max_denominator=2) == Poly([F(1, 7), 3], ring=QQ)
    assert Poly.from_numpy(np.polynomial.Polynomial([0.1, 0.2]), ring=QQ, max_denominator=100) == \
        Poly([F(1, 10), F(1, 5)], ring=QQ)


def test_max_denominator_from_sympy_and_refusals():
    x = sympy.Symbol("x")
    p = sympy.Poly(0.1 * x + 0.25, x)                                          # a float (RR) domain
    assert Poly.from_sympy(p, ring=QQ, max_denominator=100) == Poly([F(1, 4), F(1, 10)], ring=QQ)
    assert Poly.from_sympy(p, ring=QQ)[1].denominator > 10 ** 6                # exact otherwise
    for ring in (ZZ, RR):
        with pytest.raises(ValueError):
            Poly.from_numpy([1.0], ring=ring, max_denominator=10)
    with pytest.raises(ValueError):
        Poly.from_numpy([1.0], max_denominator=10)                             # the ring would be RR
    for bad in (0, -3, 1.5, True):
        with pytest.raises(ValueError):
            Poly.from_numpy([0.5], ring=QQ, max_denominator=bad)
    with pytest.raises(ValueError):
        Poly.from_sympy(sympy.Poly(x + 1, x), ring=ZZ, max_denominator=10)


@needs_gint
def test_max_denominator_for_gaussian_rationals():
    import gint
    q = Poly.from_numpy([0.1 + 0.25j], ring=QI, max_denominator=100)
    assert q == Poly([gint.Qi(F(1, 10), F(1, 4))], ring=QI)
    assert Poly.from_numpy([0.1 + 0.25j], ring=QI)[0].real.denominator > 10 ** 6
