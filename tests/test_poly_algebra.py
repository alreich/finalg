"""Tests for gcd, roots, irreducibility, quotient rings and finite fields (phase 6)."""

import itertools
import random
from fractions import Fraction
from functools import lru_cache

import pytest

from finalg import generate_algebra_mod_n, generate_nxn_matrix_algebra, make_finite_algebra
from finalg.poly import (QI, QQ, RR, ZI, ZZ, FinalgRing, Poly, find_irreducible, galois_field,
                         quotient_ring)

sympy = pytest.importorskip("sympy")
np = pytest.importorskip("numpy")

F = Fraction


def _has(package, attribute):
    try:
        module = __import__(package)
    except ImportError:
        return False
    return hasattr(module, attribute)  # PyPI has an unrelated package named gint


needs_gint = pytest.mark.skipif(not _has("gint", "Zi"), reason="gaussian-integers not installed")


@lru_cache(maxsize=None)
def _zp(p):
    return FinalgRing(generate_algebra_mod_n(p))


@lru_cache(maxsize=None)
def _gf(p, n):
    return FinalgRing(galois_field(p, n))


def _matrices():
    return FinalgRing(generate_nxn_matrix_algebra(generate_algebra_mod_n(2))[0])


def _no_identity():
    """2Z/8Z, a ring without an identity."""
    values = [0, 2, 4, 6]
    add = [[values.index((a + b) % 8) for b in values] for a in values]
    mult = [[values.index((a * b) % 8) for b in values] for a in values]
    return FinalgRing(make_finite_algebra("2Z8", "Even residues mod 8", [str(v) for v in values],
                                          add, mult))


def _random_poly(ring, rng, max_degree=5, elements=None):
    elements = elements if elements is not None else ring.elements
    return Poly([rng.choice(elements) for _ in range(rng.randint(0, max_degree + 1))], ring=ring)


def _sympy(p):
    return p.to_sympy()


# ---------------- Ring hooks ----------------

@needs_gint
def test_gaussian_rings_is_field():
    assert QI.is_field and not ZI.is_field


def test_is_field_and_is_exact():
    assert QQ.is_field and RR.is_field and not ZZ.is_field
    assert RR.is_exact is False and QQ.is_exact and ZZ.is_exact
    assert _zp(5).is_field and not _zp(4).is_field and not _zp(6).is_field
    assert not _matrices().is_field and not _no_identity().is_field
    assert _gf(2, 3).is_field and _gf(3, 2).is_field


# ---------------- gcd, xgcd, lcm ----------------

def test_gcd_over_the_integers():
    assert Poly([-1, 0, 1]).gcd(Poly([1, 1])) == Poly([1, 1])
    assert Poly([2, 4]).gcd(Poly([4, 8, 4])) == Poly([2])                  # contents count
    assert Poly([6, 0, 6]).gcd(Poly([-9, 0, 9])) == Poly([3])
    assert Poly([-4, -6]).gcd(0) == Poly([4, 6])                          # a positive leading coefficient
    assert Poly([]).gcd(Poly([0])).is_zero()
    assert Poly([3]).gcd(Poly([5])) == Poly([1])
    assert Poly([1, 1]).gcd(5) == Poly([1])


def test_gcd_agrees_with_sympy():
    rng = random.Random(12)
    for ring, elements in [(ZZ, range(-6, 7)), (QQ, [F(a, b) for a in range(-4, 5) for b in (1, 2, 3)])]:
        for _ in range(40):
            common = _random_poly(ring, rng, 2, list(elements))
            p = common * _random_poly(ring, rng, 2, list(elements))
            q = common * _random_poly(ring, rng, 2, list(elements))
            expected = sympy.gcd(_sympy(p), _sympy(q))
            assert p.gcd(q) == Poly.from_sympy(expected, ring=ring)
    for prime in (2, 3, 7):
        ring = _zp(prime)
        for _ in range(40):
            common = _random_poly(ring, rng, 2)
            p, q = common * _random_poly(ring, rng, 2), common * _random_poly(ring, rng, 2)
            assert p.gcd(q) == Poly.from_sympy(sympy.gcd(_sympy(p), _sympy(q)), ring=ring)


@pytest.mark.parametrize("ring", ["QQ", "F5", "GF4", "GF9"])
def test_xgcd_and_lcm_over_fields(ring):
    ring = {"QQ": QQ, "F5": _zp(5), "GF4": _gf(2, 2), "GF9": _gf(3, 2)}[ring]
    rng = random.Random(3)
    elements = [F(a, b) for a in range(-3, 4) for b in (1, 2)] if ring == QQ else ring.elements
    for _ in range(40):
        p, q = _random_poly(ring, rng, 4, elements), _random_poly(ring, rng, 4, elements)
        g, s, t = p.xgcd(q)
        assert s * p + t * q == g and g == p.gcd(q)
        if not g.is_zero():
            assert g.leading_coefficient == ring.one
            assert (p % g).is_zero() and (q % g).is_zero()
        if not p.is_zero() and not q.is_zero():
            m = p.lcm(q)
            assert (m % p).is_zero() and (m % q).is_zero()
            assert m * g == (p * q).monic()
        else:
            assert p.lcm(q).is_zero()


def test_gcd_refusals_and_variables():
    for ring in (RR, _zp(4), _matrices()):
        with pytest.raises(TypeError):
            Poly([1], ring=ring).gcd(Poly([1], ring=ring))
    with pytest.raises(TypeError):
        Poly([1, 1]).xgcd(Poly([1]))                                       # ZZ is not a field
    with pytest.raises(TypeError):
        Poly([1, 1]).lcm(Poly([1]))
    with pytest.raises(TypeError):
        Poly([1, 1]).gcd("junk")
    with pytest.raises(ValueError):
        Poly([1, 1]).gcd(Poly([1], ring=QQ))                               # different rings
    with pytest.raises(ValueError):
        Poly([1, 1], var="s").gcd(Poly([1, 1], var="t"))
    assert Poly([-1, 0, 1], var="t").gcd(Poly([1, 1], var="t")).var == "t"
    assert Poly([-1, 0, 1], var="t").gcd(Poly([1])).var == "t"


@needs_gint
def test_gcd_over_gaussian_rationals_and_integers():
    import gint
    Qi = gint.Qi
    p = Poly([1, 0, 1], ring=QI)                                           # (x - i)(x + i)
    q = Poly([Qi(0, 1), 1], ring=QI)                                       # i + x
    assert p.gcd(q) == q.monic() == q
    with pytest.raises(TypeError):
        Poly([1, 0, 1], ring=ZI).gcd(Poly([1], ring=ZI))


def test_monic_and_powmod():
    assert Poly([2, 4], ring=QQ).monic() == Poly([F(1, 2), 1], ring=QQ)
    assert Poly([1, 2, 3], ring=_zp(5)).monic().leading_coefficient == _zp(5).one
    with pytest.raises(ValueError):
        Poly([1, 2]).monic()                                                # 2 is not a unit of ZZ
    matrices = _matrices()
    with pytest.raises(TypeError):
        Poly([matrices.one, matrices.one], ring=matrices).monic()          # noncommutative
    x = Poly([0, 1])
    f = Poly([-1, 0, 1])
    assert x.powmod(10, f) == x ** 10 % f
    assert x.powmod(0, f) == Poly([1]) and (x + 1).powmod(7, Poly([1, 0, 0, 1])) == (x + 1) ** 7 % Poly([1, 0, 0, 1])
    with pytest.raises(ValueError):
        x.powmod(-1, f)
    assert Poly([3, 1], ring=_zp(7)).powmod(6, Poly([1, 0, 1], ring=_zp(7))) == \
        (Poly([3, 1], ring=_zp(7)) ** 6) % Poly([1, 0, 1], ring=_zp(7))


# ---------------- Roots ----------------

def test_roots_over_the_integers_and_rationals():
    assert Poly([-6, 11, -6, 1]).roots() == [1, 2, 3]
    assert Poly([-6, 11, -6, 1]).roots(multiplicities=True) == {1: 1, 2: 1, 3: 1}
    assert Poly([0, 0, -1, 0, 1]).roots(True) == {-1: 1, 0: 2, 1: 1}
    assert Poly([1, 0, 1]).roots() == [] and Poly([5]).roots() == []
    assert Poly([-2, 0, 1]).roots() == []                                  # irrational
    assert Poly([2, -3, 2]).roots() == [] and Poly([-1, 2], ring=QQ).roots() == [F(1, 2)]
    assert Poly([-1, 2]).roots() == []                                      # 1/2 is not an integer
    assert Poly([F(1, 6), F(-5, 6), 1], ring=QQ).roots(True) == {F(1, 3): 1, F(1, 2): 1}
    assert Poly([-8, 12, -6, 1]).roots(True) == {2: 3}
    assert all(type(r) is int for r in Poly([-6, 11, -6, 1]).roots())


def test_roots_agree_with_sympy():
    rng = random.Random(5)
    for _ in range(60):
        p = Poly.from_roots([rng.randint(-6, 6) for _ in range(rng.randint(0, 4))]) * \
            Poly([rng.randint(1, 5), rng.randint(0, 3), rng.randint(1, 4)])
        expected = {int(r): m for r, m in sympy.roots(_sympy(p), filter="Z").items()} \
            if not p.is_constant() else {}
        assert p.roots(True) == expected
        q = Poly({d: F(c, rng.randint(1, 4)) for d, c in p.items()}, ring=QQ)
        assert q.roots(True) == {F(int(r.p), int(r.q)): m for r, m in sympy.roots(_sympy(q), filter="Q").items()}


def test_roots_over_finite_rings():
    z4 = _zp(4)
    assert Poly([0, 0, 1], ring=z4).roots() == [z4.coerce(0), z4.coerce(2)]       # 2 is a zero divisor
    f5 = _zp(5)
    p = Poly.from_roots([1, 1, 2], ring=f5)
    assert p.roots() == [f5.coerce(1), f5.coerce(2)]
    assert p.roots(True) == {f5.coerce(1): 2, f5.coerce(2): 1}
    gf4 = _gf(2, 2)
    p = Poly([1, 1, 1], ring=gf4)                                          # 1 + x + x^2 splits over GF(4)
    assert len(p.roots()) == 2 and all(p(r) == gf4.zero for r in p.roots())
    assert Poly([1, 1, 1], ring=_zp(2)).roots() == []


@pytest.mark.parametrize("prime", [3, 5, 7])
def test_root_multiplicities_factor_the_polynomial(prime):
    ring = _zp(prime)
    rng = random.Random(prime)
    for _ in range(40):
        p = _random_poly(ring, rng, 5)
        if p.is_zero():
            continue
        found = p.roots(True)
        rest = p
        for r, m in found.items():
            for _ in range(m):
                rest = rest // Poly([-r, 1], ring=ring)
        assert rest.roots() == [] and rest * Poly.from_roots(
            [r for r, m in found.items() for _ in range(m)], ring=ring) == p
        assert sum(found.values()) <= p.degree


def test_roots_refusals():
    with pytest.raises(ValueError):
        Poly([]).roots()
    with pytest.raises(TypeError):
        Poly([1.0, 1.0]).roots()
    matrices = _matrices()
    p = Poly([matrices.elements[3], matrices.one], ring=matrices)
    assert isinstance(p.roots(), list)                                       # brute force works
    with pytest.raises(TypeError):
        p.roots(multiplicities=True)                                         # noncommutative
    no_one = _no_identity()
    q = Poly([no_one.elements[1], no_one.elements[2]], ring=no_one)
    assert isinstance(q.roots(), list)
    with pytest.raises(ValueError):
        q.roots(multiplicities=True)


def test_numeric_roots():
    r = sorted(Poly.from_roots([1, 2, 3]).numeric_roots().real)
    assert np.allclose(r, [1, 2, 3])
    assert np.allclose(sorted(Poly([1, 0, 1]).numeric_roots(), key=lambda z: z.imag), [-1j, 1j])
    assert np.allclose(sorted(Poly([-2.0, 0.0, 1.0]).numeric_roots().real), [-2 ** 0.5, 2 ** 0.5])
    assert len(Poly([7]).numeric_roots()) == 0
    with pytest.raises(ValueError):
        Poly([]).numeric_roots()
    with pytest.raises(TypeError):
        Poly([1, 1], ring=_zp(5)).numeric_roots()


# ---------------- Irreducibility ----------------

def _monic_polynomials(ring, degree):
    for digits in itertools.product(ring.elements, repeat=degree):
        yield Poly(dict(enumerate(reversed(digits))) | {degree: ring.one}, ring=ring)


@pytest.mark.parametrize("prime,degree", [(2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (5, 2), (5, 3)])
def test_irreducible_over_prime_fields_agrees_with_sympy(prime, degree):
    ring = _zp(prime)
    count = 0
    for p in _monic_polynomials(ring, degree):
        mine = p.is_irreducible()
        assert mine == _sympy(p).is_irreducible
        count += mine
    # The number of monic irreducible polynomials of degree n over F_q (Gauss's formula)
    mobius = {1: 1, 2: -1, 3: -1, 4: 0, 5: -1}
    expected = sum(mobius[d] * prime ** (degree // d) for d in range(1, degree + 1) if degree % d == 0) // degree
    assert count == expected


@pytest.mark.parametrize("p,n,degree,expected", [(2, 2, 2, 6), (2, 2, 3, 20), (3, 2, 2, 36)])
def test_irreducible_counts_over_extension_fields(p, n, degree, expected):
    assert sum(f.is_irreducible() for f in _monic_polynomials(_gf(p, n), degree)) == expected


def test_irreducible_edge_cases():
    f5 = _zp(5)
    assert not Poly([], ring=f5).is_irreducible() and not Poly([3], ring=f5).is_irreducible()
    assert Poly([1, 3], ring=f5).is_irreducible() and Poly([2, 4], ring=f5).is_irreducible()   # degree 1, any lc
    assert Poly([2, 0, 2], ring=f5).is_irreducible() is False                                 # (x-2)(x+2) scaled
    assert Poly([2, 0, 3], ring=f5).monic().is_irreducible() == Poly([2, 0, 3], ring=f5).is_irreducible()
    with pytest.raises(TypeError):
        Poly([1, 0, 1], ring=_zp(4)).is_irreducible()
    with pytest.raises(TypeError):
        Poly([1.0, 1.0]).is_irreducible()


def test_irreducible_over_the_integers_and_rationals():
    assert Poly([1, 0, 1]).is_irreducible() and Poly([-2, 0, 1]).is_irreducible()
    assert Poly([1, 0, 0, 0, 1]).is_irreducible()                       # x^4 + 1
    assert not Poly([-1, 0, 1]).is_irreducible() and not Poly([2, 2]).is_irreducible()
    assert not Poly([1, 1, 1, 1, 1, 1]).is_irreducible()
    assert Poly([7]).is_irreducible() and Poly([-7]).is_irreducible() and not Poly([9]).is_irreducible()
    assert not Poly([1]).is_irreducible() and not Poly([]).is_irreducible()
    assert Poly([2, 2], ring=QQ).is_irreducible() and Poly([1, 0, 1], ring=QQ).is_irreducible()
    assert not Poly([-1, 0, 1], ring=QQ).is_irreducible() and not Poly([3], ring=QQ).is_irreducible()
    rng = random.Random(8)
    for _ in range(40):
        p = Poly([rng.randint(-5, 5) for _ in range(rng.randint(2, 6))])
        if p.degree < 1:
            continue
        expected = _content(p) == 1 and sympy.Poly(_sympy(p).as_expr(), domain="QQ").is_irreducible
        assert p.is_irreducible() == expected


def _content(p):
    from math import gcd
    g = 0
    for _, c in p.items():
        g = gcd(g, c)
    return g


@needs_gint
def test_irreducible_over_gaussian_rationals():
    assert Poly([-2, 0, 1], ring=QI).is_irreducible()
    assert not Poly([1, 0, 1], ring=QI).is_irreducible()                    # (x - i)(x + i)
    assert Poly([1, 1], ring=QI).is_irreducible()
    with pytest.raises(TypeError):
        Poly([1, 1], ring=ZI).is_irreducible()


# ---------------- Quotient rings and finite fields ----------------

def test_find_irreducible_and_galois_field():
    f = find_irreducible(_zp(2), 3)
    assert f.degree == 3 and f.leading_coefficient == _zp(2).one and f.is_irreducible()
    for p, n in [(2, 2), (2, 3), (3, 2), (2, 4), (5, 2), (3, 3)]:
        field = galois_field(p, n)
        assert type(field).__name__ == "Field" and field.order == p ** n
        ring = FinalgRing(field)
        assert ring.is_field
        assert ring.int_multiple(p, ring.one) == ring.zero                      # characteristic p
        # Every nonzero a has a ** (q - 1) == 1
        for a in ring.elements:
            if a != ring.zero:
                power = ring.one
                for _ in range(p ** n - 1):
                    power = power * a
                assert power == ring.one
    assert galois_field(7).order == 7 and type(galois_field(7)).__name__ == "Field"
    for bad in [(4, 1), (6, 2), (1, 2), (3, 0)]:
        with pytest.raises(ValueError):
            galois_field(*bad)


def test_different_irreducible_polynomials_give_isomorphic_fields():
    f5 = _zp(3)
    a = quotient_ring(Poly([1, 0, 1], ring=f5))               # x^2 + 1
    b = quotient_ring(Poly([2, 1, 1], ring=f5))               # x^2 + x + 2
    assert type(a).__name__ == type(b).__name__ == "Field"
    assert a.fast_isomorphic(b)
    c = quotient_ring(Poly([1, 1, 1], ring=_zp(2)))
    assert c.fast_isomorphic(galois_field(2, 2)) and not a.fast_isomorphic(galois_field(2, 4))


def test_quotient_ring_arithmetic_matches_polynomial_arithmetic():
    z5 = _zp(5)
    f = Poly([2, 0, 1, 1], ring=z5)                                         # x^3 + x^2 + 2, perhaps reducible
    ring = quotient_ring(f)
    assert ring.order == 125
    elements = FinalgRing(ring)
    rng = random.Random(14)
    for _ in range(30):
        a, b = (Poly([rng.choice(z5.elements) for _ in range(3)], ring=z5) for _ in range(2))
        name = lambda p: str(Poly(dict((p % f).items()), ring=z5, var="a")).replace(" ", "")
        product = elements.coerce(name(a)) * elements.coerce(name(b))
        assert product.name == name(a * b)
        total = elements.coerce(name(a)) + elements.coerce(name(b))
        assert total.name == name(a + b)
    assert elements.zero.name == "0" and elements.one.name == "1"
    assert type(ring).__name__ == ("Field" if f.is_irreducible() else "Ring")


def test_quotient_rings_with_zero_divisors():
    z2 = _zp(2)
    ring = quotient_ring(Poly([1, 0, 1], ring=z2))                           # (x + 1)^2
    assert type(ring).__name__ == "Ring" and ring.order == 4
    elements = FinalgRing(ring)
    nilpotent = elements.coerce("1+a")
    assert nilpotent * nilpotent == elements.zero
    z4 = _zp(4)
    r4 = quotient_ring(Poly([1, 0, 1], ring=z4))
    assert type(r4).__name__ == "Ring" and r4.order == 16
    assert r4.fast_isomorphic(quotient_ring(Poly([3, 0, 3], ring=z4)))      # leading coefficient 3 is a unit: same ideal


def test_quotient_ring_refusals():
    with pytest.raises(ValueError):
        quotient_ring(Poly([1, 0, 1]))                                       # ZZ is infinite
    with pytest.raises(ValueError):
        quotient_ring(Poly([1], ring=_zp(5)))                                # degree 0
    with pytest.raises(ValueError):
        quotient_ring(Poly([1, 2], ring=_zp(4)))                             # 2 is not a unit
    with pytest.raises(ValueError):
        quotient_ring(Poly([1, 0, 1], ring=_zp(5)), max_order=24)           # 25 elements
    with pytest.raises(ValueError):
        quotient_ring(Poly([_matrices().one] * 2, ring=_matrices()))        # noncommutative
    no_one = _no_identity()
    with pytest.raises(ValueError):
        quotient_ring(Poly([no_one.elements[1], no_one.elements[2]], ring=no_one))
    with pytest.raises(ValueError):
        find_irreducible(_zp(4), 2)


def test_polynomials_over_a_made_field():
    gf4 = _gf(2, 2)
    omega = gf4.coerce("a")
    p = Poly([1, 1, 1], ring=gf4)
    assert sorted(r.name for r in p.roots()) == ["1+a", "a"]
    assert p == Poly.from_roots([omega, omega * omega], ring=gf4)
    assert p.gcd(Poly([omega, 1], ring=gf4)) == Poly([omega, 1], ring=gf4)
    assert not Poly([1, 1, 1], ring=_zp(2)).roots() and Poly([1, 1, 1], ring=_zp(2)).is_irreducible()
    assert not p.is_irreducible()


def test_quotient_ring_generator_and_names():
    z2 = _zp(2)
    ring = quotient_ring(Poly([1, 1, 1], ring=z2), generator="t")
    assert ring.elements == ("0", "1", "t", "1+t") and ring.name == "F2[x]/(1+x+x^2)"
    assert Poly([1, 1, 1], ring=z2).quotient_ring().elements == ("0", "1", "a", "1+a")
    with pytest.raises(ValueError):
        quotient_ring(Poly([1, 1, 1], ring=z2), generator="1")               # an element's name
    with pytest.raises(ValueError):
        quotient_ring(Poly([1, 1, 1], ring=z2), generator="not a name")
    # Polynomials over the new ring can use x, since the elements are named with a
    field = FinalgRing(ring)
    assert Poly([field.coerce("t"), 1], ring=field).var == "x"
