"""Tests for finalg.poly: polynomials over the integers and over finalg rings."""

import copy
import itertools as it
import pickle
import random

import pytest

import finalg
from finalg import (FinalgRing, InfixNotation, Poly, generate_algebra_mod_n,
                    generate_nxn_matrix_algebra, generate_powerset_ring, make_finite_algebra)
from finalg.poly import ZZ


def _even_residues_mod_8():
    """The ring 2Z/8Z = {0, 2, 4, 6}, which has no multiplicative identity."""
    values = [0, 2, 4, 6]
    add = [[values.index((a + b) % 8) for b in values] for a in values]
    mult = [[values.index((a * b) % 8) for b in values] for a in values]
    return make_finite_algebra("2Z8", "Even residues mod 8", [str(v) for v in values],
                               add, mult)


Z4 = FinalgRing(generate_algebra_mod_n(4))
F5 = FinalgRing(generate_algebra_mod_n(5))
POWERSET = FinalgRing(generate_powerset_ring(2))
NO_ONE = FinalgRing(_even_residues_mod_8())
MATRIX = FinalgRing(generate_nxn_matrix_algebra(generate_algebra_mod_n(2))[0])  # 2x2 over Z2

SMALL_RINGS = [Z4, POWERSET, NO_ONE]
ALL_RINGS = [ZZ, Z4, F5, POWERSET, NO_ONE, MATRIX]


def _ring_id(ring):
    return "ZZ" if ring == ZZ else ring.algebra.name


def _linear_polys(ring):
    """Every polynomial of degree <= 1 over a finite ring."""
    return [Poly([a, b], ring=ring) for a, b in it.product(ring.elements, repeat=2)]


def _random_poly(ring, rng, max_degree=3):
    values = range(-9, 10) if ring == ZZ else ring.elements
    return Poly([rng.choice(values) for _ in range(rng.randint(0, max_degree + 1))], ring=ring)


def _check_axioms(p, q, r):
    assert p + q == q + p
    assert (p + q) + r == p + (q + r)
    assert (p * q) * r == p * (q * r)
    assert p * (q + r) == p * q + p * r
    assert (p + q) * r == p * r + q * r
    assert p - q == p + (-q)
    assert (p - p).is_zero()
    assert p + 0 == p


# ---------------- Ring axioms ----------------

@pytest.mark.parametrize("ring", SMALL_RINGS, ids=_ring_id)
def test_axioms_exhaustive_degree_one(ring):
    polys = _linear_polys(ring)
    for p, q, r in it.product(polys, repeat=3):
        _check_axioms(p, q, r)


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_axioms_random(ring):
    rng = random.Random(2026)
    for _ in range(200):
        _check_axioms(*(_random_poly(ring, rng) for _ in range(3)))


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_commutativity_follows_the_ring(ring):
    rng = random.Random(7)
    pairs = [(_random_poly(ring, rng), _random_poly(ring, rng)) for _ in range(200)]
    assert all(p * q == q * p for p, q in pairs) == ring.is_commutative


# ---------------- Construction and accessors ----------------

def test_construction_and_accessors():
    p = Poly([-2, -4, 7, 0, -3, 0, 0])
    assert p.ring == ZZ
    assert p.var == "x"
    assert p.degree == 4
    assert p.leading_coefficient == -3
    assert p.coefficients() == [-2, -4, 7, 0, -3]
    assert p.items() == [(0, -2), (1, -4), (2, 7), (4, -3)]
    assert (p[2], p[3], p[99]) == (7, 0, 0)
    assert Poly({4: -3, 0: -2, 1: -4, 2: 7}) == p
    assert Poly.monomial(-3, 4) == Poly([0, 0, 0, 0, -3])
    assert Poly.variable() == Poly([0, 1])


def test_zero_polynomial():
    zero = Poly()
    assert zero == Poly([0, 0]) == 0
    assert zero.degree == -1
    assert zero.leading_coefficient == 0
    assert zero.coefficients() == []
    assert not zero and zero.is_zero() and zero.is_constant()


@pytest.mark.parametrize("bad, error", [
    (lambda: Poly("1 + y", var="x"), ValueError),          # text must use the given variable
    (lambda: Poly([1 + 2j]), TypeError),                   # complex is not a coefficient ring
    (lambda: Poly({-1: 1}), ValueError),
    (lambda: Poly([1], var="2x"), ValueError),
    (lambda: Poly(["1"]), TypeError),                      # a name needs a ring
    (lambda: Poly(["7"], ring=Z4), ValueError),            # not an element
    (lambda: Poly([1], ring=NO_ONE), ValueError),          # no identity
    (lambda: Poly.variable(ring=NO_ONE), ValueError),
    (lambda: Poly(["a1"], ring=MATRIX, var="a1"), ValueError),  # clashes with an element
    (lambda: Poly([1])[-1], IndexError),
    (lambda: iter(Poly([1])), TypeError),
])
def test_bad_input(bad, error):
    with pytest.raises(error):
        bad()


def test_finalg_coefficients():
    with InfixNotation(Z4.algebra) as e:
        p = Poly([e["1"], e["2"]])              # ring inferred from the Elements
    assert p.ring == Z4
    assert p == Poly(["1", "2"], ring=Z4) == Poly([1, 2], ring=Z4) == Poly([5, -2], ring=Z4)
    assert p[0].name == "1"


def test_int_means_identity_not_element_name():
    # In the matrix ring, the identity is named 'a9' and 'a1' is something else
    assert Poly([1], ring=MATRIX)[0] == MATRIX.one
    assert MATRIX.one.name == "a9"


def test_immutable():
    p = Poly([1, 2])
    with pytest.raises(AttributeError):
        p.var = "y"
    items = p.items()
    items.clear()
    assert p.degree == 1


@pytest.mark.parametrize("p", [Poly([1, 2], var="y"), Poly(["1", "2"], ring=Z4)])
def test_copy_and_pickle(p):
    assert copy.copy(p) == p
    assert copy.deepcopy(p) == p
    assert pickle.loads(pickle.dumps(p)) == p


# ---------------- Equality and hashing ----------------

def test_equality():
    assert Poly([1, 2]) == Poly([1, 2])
    assert Poly([1, 2]) != Poly([1, 3])
    assert Poly([1, 2]) != Poly([1, 2], var="y")
    assert Poly([5]) == Poly([5], var="y") == 5
    assert Poly([1, 2]) != "1 + 2*x"
    assert Poly([1]) != Poly([1], ring=Z4)
    assert Poly([1], ring=Z4) == Z4.one
    assert len({Poly([1, 2]), Poly([1, 2]), Poly([3]), 3}) == 2


def test_equal_rings_are_interchangeable():
    other = FinalgRing(generate_algebra_mod_n(4))
    assert other == Z4
    assert Poly([1, 2], ring=Z4) + Poly([1], ring=other) == Poly([2, 2], ring=Z4)


def test_mixing_rings_is_an_error():
    with pytest.raises(ValueError):
        Poly([1], ring=Z4) + Poly([1], ring=F5)
    with pytest.raises(ValueError):
        Poly([1]) * Poly([1], ring=Z4)
    with pytest.raises(ValueError):
        Poly([1], ring=Z4) + F5.one


# ---------------- Arithmetic ----------------

def test_integer_arithmetic():
    p, q = Poly([1, 2]), Poly([1, -2])
    assert p + q == 2
    assert p - q == Poly([0, 4])
    assert p * q == Poly([1, 0, -4])
    assert -p == Poly([-1, -2])
    assert p ** 2 == Poly([1, 4, 4])
    assert p ** 0 == 1
    assert 3 * p == p * 3 == Poly([3, 6])
    assert 1 + p == p + 1 == Poly([2, 2])
    assert 1 - p == Poly([0, -2])


def test_integer_arithmetic_against_sympy():
    sympy = pytest.importorskip("sympy")
    x = sympy.symbols("x")

    def to_sympy(p):
        return sympy.Poly(sum((c * x ** d for d, c in p.items()), sympy.Integer(0)), x)

    rng = random.Random(11)
    for _ in range(100):
        p, q = _random_poly(ZZ, rng, 6), _random_poly(ZZ, rng, 6)
        assert to_sympy(p + q) == to_sympy(p) + to_sympy(q)
        assert to_sympy(p * q) == to_sympy(p) * to_sympy(q)
        assert to_sympy(p ** 3) == to_sympy(p) ** 3
        assert to_sympy(p(q)) == to_sympy(p).compose(to_sympy(q))


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_power_is_repeated_multiplication(ring):
    rng = random.Random(3)
    for _ in range(20):
        p = _random_poly(ring, rng, 2)
        product = p
        for n in range(1, 6):
            assert p ** n == product
            product = product * p


def test_power_errors():
    with pytest.raises(ValueError):
        Poly([1, 1]) ** -1
    with pytest.raises(TypeError):
        Poly([1, 1]) ** 0.5
    with pytest.raises(ValueError):
        Poly(["2"], ring=NO_ONE) ** 0


def test_degree_can_drop():
    p = Poly(["0", "2"], ring=Z4)
    assert (p * p).is_zero()
    assert Poly(["1", "2"], ring=Z4) ** 2 == Z4.one


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_integer_multiples(ring):
    rng = random.Random(5)
    p = _random_poly(ring, rng)
    total = Poly(ring=ring)
    for n in range(12):
        assert n * p == total == p * n
        assert -n * p == -total
        total = total + p


def test_scalars_keep_their_side():
    a, b = next((a, b) for a, b in it.product(MATRIX.elements, repeat=2) if a * b != b * a)
    p = Poly([b, b], ring=MATRIX)
    assert a * p == Poly([a * b, a * b], ring=MATRIX)
    assert p * a == Poly([b * a, b * a], ring=MATRIX)
    assert a.name * p == a * p
    assert a * p != p * a
    assert a + p == p + a


def test_element_defers_to_unknown_operands():
    with pytest.raises(TypeError):
        Z4.one + 1
    with pytest.raises(TypeError):
        Z4.one * "1"


def test_variables():
    y = Poly([1, 2], var="y")
    assert (y + y).var == (y * y).var == (y ** 2).var == (-y).var == "y"
    assert (y + y).items() == [(0, 2), (1, 4)]
    assert (Poly([3]) * y).var == "y"
    assert (y + Poly([3])).var == "y"
    for operation in (lambda: y + Poly([0, 1]), lambda: y * Poly([0, 1])):
        with pytest.raises(ValueError):
            operation()


# ---------------- Evaluation and composition ----------------

def test_integer_evaluation():
    p = Poly([-2, -4, 7, 0, -3])
    assert p(3) == -194
    assert p(0) == -2
    assert Poly()(5) == 0
    assert Poly({1000: 1})(-1) == 1


def test_composition():
    p, q = Poly([-2, -4, 7]), Poly([1, 2], var="y")
    r = p(q)
    assert r.var == "y"
    assert all(r(n) == p(q(n)) for n in range(-5, 6))


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_evaluation_matches_sum_of_powers(ring):
    rng = random.Random(13)
    for _ in range(50):
        p = _random_poly(ring, rng, 4)
        r = rng.choice(range(-4, 5) if ring == ZZ else ring.elements)
        left, right = ring.zero, ring.zero
        for d, c in p.items():
            if d == 0:
                left, right = left + c, right + c
                continue
            power = r
            for _ in range(d - 1):
                power = power * r
            left, right = left + c * power, right + power * c
        assert p(r) == left
        assert p.evaluate(r, coefficients="right") == right


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_evaluating_a_sum(ring):
    rng = random.Random(17)
    for _ in range(50):
        p, q = _random_poly(ring, rng), _random_poly(ring, rng)
        r = rng.choice(range(-4, 5) if ring == ZZ else ring.elements)
        assert (p + q)(r) == p(r) + q(r)
        if ring.is_commutative:
            assert (p * q)(r) == p(r) * q(r)


def test_evaluating_a_product_over_a_noncommutative_ring():
    a, b = next((a, b) for a, b in it.product(MATRIX.elements, repeat=2) if a * b != b * a)
    p, q = Poly.variable(ring=MATRIX), Poly([a], ring=MATRIX)
    assert (p * q)(b) == a * b
    assert p(b) * q(b) == b * a


def test_evaluate_rejects_bad_side():
    with pytest.raises(ValueError):
        Poly([1]).evaluate(1, coefficients="middle")


def test_same_function():
    ring = FinalgRing(generate_algebra_mod_n(2))
    x = Poly.variable(ring=ring)
    assert x ** 2 != x
    assert (x ** 2).same_function(x)
    assert not x.same_function(x + 1)
    with pytest.raises(ValueError):
        Poly([1]).same_function(Poly([1]))


# ---------------- repr ----------------

def test_repr():
    assert repr(Poly([-2, -4, 1])) == "Poly([-2, -4, 1])"
    assert repr(Poly([1, 2], var="y")) == "Poly([1, 2], var='y')"
    assert repr(Poly()) == "Poly([])"
    assert repr(Poly({0: 1, 30: -5})) == "Poly({0: 1, 30: -5})"
    # assert repr(Poly(["1", "2"], ring=Z4)) == "Poly(['1', '2'], ring=FinalgRing(<R4>))"
    assert repr(Poly(["1", "2"], ring=Z4)) == "Poly(['1', '2'], ring=FinalgRing(<Z4>))"


def test_integer_repr_round_trip():
    rng = random.Random(19)
    for _ in range(100):
        p = _random_poly(ZZ, rng, 8)
        assert eval(repr(p), {"Poly": Poly}) == p


def test_top_level_exports():
    assert finalg.Poly is Poly
    assert finalg.FinalgRing is FinalgRing


# ---------------- Phase 4: division, derivative, from_roots ----------------

def _unit_leading(ring, rng, max_degree=3):
    """A random nonzero polynomial whose leading coefficient is a unit, or None."""
    elements = [-1, 0, 1, 2, 3] if ring == ZZ else list(ring.elements)
    units = [a for a in elements if ring.one is not None and ring.is_unit(a)]
    if not units:
        return None
    degree = rng.randint(0, max_degree)
    terms = {i: rng.choice(elements) for i in range(degree)}
    terms[degree] = rng.choice(units)
    return Poly(terms, ring=ring)


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_division_identities(ring):
    rng = random.Random(21)
    tried = 0
    for _ in range(60):
        d = _unit_leading(ring, rng)
        if d is None:
            break
        p = _random_poly(ring, rng, 6)
        for side in ("right", "left"):
            q, r = p.divmod(d, side=side)
            assert r.degree < d.degree
            assert (q * d + r if side == "right" else d * q + r) == p
        q, r = divmod(p, d)
        assert (q, r) == p.divmod(d) and p // d == q and p % d == r
        tried += 1
    assert tried or ring is NO_ONE or ring.one is None


def test_division_unique_and_exact():
    p, d = Poly([-6, 1, 1, 1]), Poly([1, 1])
    q, r = divmod(p, d)
    assert q == Poly([1, 0, 1]) and r == Poly([-7])
    assert q * d + r == p
    assert (p * d) // d == p and (p * d) % d == 0
    assert Poly([1, 2, 3]) // Poly([0, 1]) == Poly([2, 3])
    assert Poly([1, 2, 3]) % Poly([0, 1]) == Poly([1])
    assert Poly([1, 2]) // Poly([1, 0, 1]) == 0       # lower degree dividend


def test_division_by_constants_terminates_and_stays_integral():
    p = Poly([4, -6, 8])
    q, r = divmod(p, Poly([-1]))
    assert q == -p and r == 0 and all(type(c) is int for _, c in q.items())
    assert p // 1 == p and p % 1 == 0
    with pytest.raises(ValueError):
        p // 2                                   # 2 is not a unit of ZZ: no silent floats
    with pytest.raises(ValueError):
        Poly([1, 2, 3]) // Poly([1, 2])
    with pytest.raises(ZeroDivisionError):
        p // 0
    with pytest.raises(ZeroDivisionError):
        divmod(p, Poly([]))
    with pytest.raises(ZeroDivisionError):
        p % Poly([0])


def test_division_scalar_operands_and_variables():
    p = Poly([1, 2, 3], var="t")
    q, r = divmod(p, Poly([1, 1], var="t"))
    assert q.var == "t" and r.var == "t"
    assert (5 // Poly([1])) == 5 and divmod(7, Poly([1])) == (Poly([7]), Poly([]))
    assert 7 % Poly([1, 1]) == 7 and 7 // Poly([1, 1]) == 0
    with pytest.raises(TypeError):
        p.divmod("junk")
    with pytest.raises(TypeError):
        p // object()
    with pytest.raises(ValueError):
        p.divmod(Poly([1]), side="up")


def test_division_noncommutative_sides_differ():
    ring = MATRIX
    elems = list(ring.elements)
    rng = random.Random(3)
    found = False
    for _ in range(200):
        a = rng.choice([e for e in elems if ring.is_unit(e)])
        b = rng.choice(elems)
        p = Poly({3: rng.choice(elems), 2: rng.choice(elems), 0: b}, ring=ring)
        d = Poly({1: a, 0: rng.choice(elems)}, ring=ring)
        qr, rr = p.divmod(d)
        ql, rl = p.divmod(d, side="left")
        assert qr * d + rr == p and d * ql + rl == p
        found = found or (qr, rr) != (ql, rl)
    assert found


def test_division_zero_divisor_rings():
    Z6 = FinalgRing(generate_algebra_mod_n(6))
    d = Poly([1, 5], ring=Z6)                     # leading 5 is a unit mod 6
    p = Poly([1, 2, 3, 4], ring=Z6)
    q, r = divmod(p, d)
    assert q * d + r == p and r.degree < 1
    with pytest.raises(ValueError):
        p // Poly([1, 2], ring=Z6)                # 2 is a zero divisor
    with pytest.raises(ValueError):
        p // Poly([1, 3], ring=Z6)


def test_division_ring_without_identity():
    a = NO_ONE.elements[1]
    p = Poly([a, a, a], ring=NO_ONE)
    with pytest.raises(ValueError):
        p // Poly([a], ring=NO_ONE)


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_ring_inverse_and_is_unit(ring):
    if ring == ZZ:
        return                                   # covered by test_zz_inverse...
    if ring.one is None:
        assert all(ring.inverse(a) is None for a in ring.elements)
        return
    for a in ring.elements:
        b = ring.inverse(a)
        if b is None:
            assert not ring.is_unit(a)
            assert not any(a * c == ring.one and c * a == ring.one for c in ring.elements)
        else:
            assert ring.is_unit(a) and a * b == ring.one and b * a == ring.one
    assert ring.inverse(ring.one) == ring.one


def test_zz_inverse_and_custom_infinite_ring_error():
    assert [ZZ.inverse(a) for a in (2, 1, -1, 0)] == [None, 1, -1, None]
    from finalg.poly import CoefficientRing

    class Infinite(CoefficientRing):
        zero, one, is_commutative = 0, 1, True
        elements = None

        def is_element(self, a):
            return True

        def coerce(self, a):
            return a

    with pytest.raises(NotImplementedError):
        Infinite().inverse(3)


@pytest.mark.parametrize("ring", ALL_RINGS, ids=_ring_id)
def test_derivative_laws(ring):
    rng = random.Random(8)
    for _ in range(30):
        p, q = _random_poly(ring, rng, 5), _random_poly(ring, rng, 5)
        assert (p + q).derivative() == p.derivative() + q.derivative()
        assert p.derivative(0) == p
        assert p.derivative(2) == p.derivative().derivative()
        if ring.is_commutative:
            assert (p * q).derivative() == p.derivative() * q + p * q.derivative()
        assert p.derivative(p.degree + 1).is_zero()


def test_derivative_values_and_errors():
    p = Poly([1, 2, 3, 4])
    assert p.derivative() == Poly([2, 6, 12])
    assert p.derivative(2) == Poly([6, 24]) and p.derivative(3) == Poly([24])
    assert Poly([5]).derivative().is_zero() and Poly([]).derivative().is_zero()
    assert Poly([1, 1, 1, 1, 1], ring=F5).derivative() == Poly([1, 2, 3, 4], ring=F5)
    assert Poly([0, 0, 0, 0, 0, 1], ring=F5).derivative().is_zero()    # x^5 in char 5
    assert Poly([1, 2, 3], var="t").derivative().var == "t"
    with pytest.raises(ValueError):
        p.derivative(-1)


def test_from_roots():
    assert Poly.from_roots([1, 2, 3]) == Poly([-6, 11, -6, 1])
    assert Poly.from_roots([]) == Poly([1])
    p = Poly.from_roots([2, -1], var="t")
    assert p.var == "t" and p.ring == ZZ and p(2) == 0 and p(-1) == 0
    assert Poly.from_roots([1, 2], ring=Z4) == Poly([2, 1, 1], ring=Z4)
    q = Poly.from_roots([1, 1, 1])
    assert q.derivative(2)(1) == 0 and q == Poly([-1, 3, -3, 1])
    with pytest.raises(ValueError):
        Poly.from_roots([2], ring=NO_ONE)
