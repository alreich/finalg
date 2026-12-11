"""Tests for the text format of finalg.poly: str, parsing and LaTeX."""

import itertools as it
import random

import pytest

from finalg import (FinalgRing, Poly, generate_algebra_mod_n, generate_nxn_matrix_algebra,
                    generate_powerset_ring, make_finite_algebra)
from finalg.poly import ZZ
from finalg.poly.text import parse_terms


def _ring_from_values(values, modulus, names):
    """The ring Z_modulus restricted to values, with element v named names[v]."""
    add = [[values.index((a + b) % modulus) for b in values] for a in values]
    mult = [[values.index((a * b) % modulus) for b in values] for a in values]
    return make_finite_algebra("R", "Test ring", [names[v] for v in values], add, mult)


Z4 = FinalgRing(generate_algebra_mod_n(4))
F5 = FinalgRing(generate_algebra_mod_n(5))
# Z11 with unpadded names, in which '1' is a prefix of '10'
Z11 = FinalgRing(_ring_from_values(list(range(11)), 11, {v: str(v) for v in range(11)}))
POWERSET = FinalgRing(generate_powerset_ring(2))
MATRIX = FinalgRing(generate_nxn_matrix_algebra(generate_algebra_mod_n(2))[0])
NO_ONE = FinalgRing(_ring_from_values([0, 2, 4, 6], 8, {v: str(v) for v in range(8)}))
# Z4 in which the identity is named '3' and the element named '1' is the integer 3
SWAPPED = FinalgRing(_ring_from_values([0, 1, 2, 3], 4, {0: "0", 1: "3", 2: "2", 3: "1"}))
DIRECT = FinalgRing(generate_algebra_mod_n(2) * generate_algebra_mod_n(3))  # names like 1:2

FINITE_RINGS = [Z4, F5, POWERSET, MATRIX, NO_ONE, SWAPPED, DIRECT]


def _id(ring):
    return "ZZ" if ring == ZZ else ring.algebra.name


# ---------------- Output ----------------

def test_integer_examples():
    assert str(Poly([-2, -4, 1])) == "-2 - 4*x + x^2"
    assert str(Poly([1, 1])) == "1 + x"
    assert str(Poly([0, -1])) == "-x"
    assert str(Poly([5, -1, -1])) == "5 - x - x^2"
    assert str(Poly([-1])) == "-1"
    assert str(Poly([1])) == "1"
    assert str(Poly({1: 3, 30: -1})) == "3*x - x^30"
    assert str(Poly([1, 2], var="t")) == "1 + 2*t"


def test_zero_polynomial_is_the_zero_element():
    assert str(Poly()) == "0"
    assert str(Poly(ring=POWERSET)) == "{}"
    assert str(Poly(ring=MATRIX)) == "a0"


def test_finalg_examples():
    assert str(Poly(["a1", 1, "a3"], ring=MATRIX)) == "a1 + x + a3*x^2"
    assert str(Poly(["{0}", "{1}"], ring=POWERSET)) == "{0} + {1}*x"
    assert str(Poly(["1", "2", "3"], ring=Z4)) == "1 + 2*x + 3*x^2"


def test_only_the_actual_identity_is_omitted():
    # In SWAPPED the identity is named '3', and the element named '1' is not the identity
    assert SWAPPED.one.name == "3"
    assert str(Poly(["3", "3", "1"], ring=SWAPPED)) == "3 + x + 1*x^2"
    # The constant term is written even if it is the identity
    assert str(Poly(["3"], ring=SWAPPED)) == "3"
    # A ring without an identity never omits a coefficient
    assert str(Poly(["2", "4"], ring=NO_ONE)) == "2 + 4*x"


def test_unsigned_rings_use_only_plus():
    for ring in FINITE_RINGS:
        for p in (Poly([ring.elements[-1], ring.elements[-1]], ring=ring), Poly(ring=ring)):
            assert "-" not in str(p)


def test_compound_coefficients_are_parenthesized():
    assert str(Poly(["1:2", "0:1", "1:1"], ring=DIRECT)) == "(1:2) + (0:1)*x + x^2"
    assert str(Poly(["1:2"], ring=DIRECT)) == "(1:2)"
    # A bracketed name is one unit, even though it contains a space
    assert str(Poly(["{0, 1}", "{0, 1}"], ring=POWERSET)) == "{0, 1} + x"
    assert str(Poly(["{}", "{0}"], ring=POWERSET)) == "{0}*x"


def test_str_of_a_substituted_variable():
    assert str(Poly([1, 2, 3], var="z")) == "1 + 2*z + 3*z^2"
    assert str(Poly([3]) + Poly([0, 1], var="y")) == "3 + y"   # a constant takes the other variable


# ---------------- LaTeX ----------------

def test_latex():
    assert Poly([-2, -4, 1]).latex() == "-2 - 4x + x^{2}"
    assert Poly([0, -1, 0, 7], var="t").latex() == "-t + 7t^{3}"
    assert Poly().latex() == "0"
    assert Poly(["a1", 1, "a3"], ring=MATRIX).latex() == r"\mathrm{a1} + x + \mathrm{a3}\cdot x^{2}"
    assert Poly(["{0}", "{1}"], ring=POWERSET).latex() == r"\mathrm{\{0\}} + \mathrm{\{1\}}\cdot x"
    assert Poly(["1", "2"], ring=Z4).latex() == "1 + 2x"
    assert Poly(["1:2", "0:1"], ring=DIRECT).latex() == r"(\mathrm{1:2}) + (\mathrm{0:1})\cdot x"
    assert Poly([1, 2], var="tau").latex() == r"1 + 2\mathit{tau}"
    assert Poly(["{0, 1}"], ring=POWERSET).latex() == r"\mathrm{\{0,\ 1\}}"


def test_repr_latex():
    assert Poly([1, 2])._repr_latex_() == "$1 + 2x$"


# ---------------- Parsing ----------------

def test_parse_integers():
    assert Poly("-2 - 4*x + x^2") == Poly([-2, -4, 1])
    assert Poly.parse("-2 - 4*x + x^2") == Poly([-2, -4, 1])
    assert Poly("x") == Poly.variable()
    assert Poly("-x") == -Poly.variable()
    assert Poly("0") == Poly()
    assert Poly("007") == Poly([7])
    assert Poly("+3") == Poly([3])


def test_parse_finalg():
    assert Poly("a1 + x + a3*x^2", ring=MATRIX) == Poly(["a1", 1, "a3"], ring=MATRIX)
    assert Poly("{0} + {1}*x", ring=POWERSET) == Poly(["{0}", "{1}"], ring=POWERSET)
    assert Poly("{0, 1} + {} * x", ring=POWERSET) == Poly(["{0, 1}"], ring=POWERSET)
    assert Poly("(1:2) + (0:1)*x + x^2", ring=DIRECT) == Poly(["1:2", "0:1", 1], ring=DIRECT)


def test_parse_is_lenient_about_spacing_and_powers():
    expected = Poly([-2, -4, 1])
    assert Poly("-2-4*x+x^2") == expected
    assert Poly("  -2 -  4 * x +\tx ^ 2 ") == expected
    assert Poly("-2 - 4*x + x**2") == expected
    assert Poly("-2 - 4*x + x ** 2") == expected
    assert Poly("(-2) + (4)*x + 0*x^5 - (3)*x - (-1)*x^2") == Poly([-2, 1, 1])


def test_parse_adds_terms_of_the_same_degree():
    assert Poly("x + x^2 + x") == Poly([0, 2, 1])
    assert Poly("1 + 3 - x + x") == Poly([4])
    assert Poly("1*x + 1*x", ring=Z4) == Poly(["0", "2"], ring=Z4)


def test_parse_large_and_sparse_degrees():
    p = Poly("1 + 5*x^1000000")
    assert p.degree == 1000000 and p[1000000] == 5
    assert Poly("-" + "x^2 - " * 500 + "1")[2] == -500


def test_parse_matches_longest_element_names():
    # '1' is a prefix of '10' in Z11, and '{0}' sits inside '{0, 1}'
    assert Poly("10 + 1*x + 10*x^2", ring=Z11) == Poly(["10", "1", "10"], ring=Z11)
    assert Poly("{0} + {0, 1}*x", ring=POWERSET) == Poly(["{0}", "{0, 1}"], ring=POWERSET)
    assert Poly("a10 + a1*x", ring=MATRIX) == Poly(["a10", "a1"], ring=MATRIX)


def test_parse_identity_is_the_ring_identity():
    # In SWAPPED the identity is named '3', so a bare variable has coefficient '3'
    assert Poly("x", ring=SWAPPED) == Poly(["0", "3"], ring=SWAPPED)
    assert Poly("x + 1*x^2", ring=SWAPPED)[2] == SWAPPED.elements[3]  # the element named '1'
    assert Poly("x^2", ring=MATRIX)[2] == MATRIX.one


def test_variable_is_inferred_or_checked():
    assert Poly("3 + 4*y").var == "y"
    assert Poly("a1 + t^2", ring=MATRIX).var == "t"
    assert Poly("3").var == "x"
    assert Poly("3 + 4*y", var="y").var == "y"
    assert Poly("3 + 4*y^2 - y").var == "y"
    assert Poly("3 + 4*velocity", var="velocity").var == "velocity"
    assert Poly("3", var="z").var == "z"
    assert parse_terms("1 + t", ZZ) == ({0: 1, 1: 1}, "t")
    assert parse_terms("7", ZZ) == ({0: 7}, None)


@pytest.mark.parametrize("text, ring, message", [
    ("", ZZ, "empty"),
    ("   ", ZZ, "empty"),
    ("1 +", ZZ, "expected a term"),
    ("1 + + x", ZZ, "expected"),
    ("1 x", ZZ, "expected '\\+'"),
    ("3x", ZZ, "explicit '\\*'"),
    ("1 + 3 x", ZZ, "explicit '\\*'"),
    ("x*3", ZZ, "expected"),
    ("1.5 + x", ZZ, "expected"),
    ("1 + x^", ZZ, "degree"),
    ("1 + x^-2", ZZ, "degree"),
    ("1 + x^y", ZZ, "degree"),
    ("1 + x y", ZZ, "expected"),
    ("1 + x + y", ZZ, "expected"),          # two variables
    ("1 + 4*xy", ZZ, "one-letter variable"),
    ("1 + 4*y + 5*z", ZZ, "expected y after"),
    ("(1 + x", ZZ, "expected"),
    ("1 + x)", ZZ, "expected"),
    ("2*3", ZZ, "expected"),
    ("1 - x", Z4, "no minus sign"),
    ("-x", MATRIX, "no minus sign"),
    ("7 + x", Z4, "expected"),              # 7 is not an element of Z4
    ("a99", MATRIX, "expected"),
    ("{2}", POWERSET, "expected"),
    ("x", NO_ONE, "no multiplicative identity"),
    ("2 + x^2", NO_ONE, "no multiplicative identity"),
])
def test_parse_errors(text, ring, message):
    with pytest.raises(ValueError, match=message):
        Poly(text, ring=ring)


def test_a_bare_compound_coefficient_is_accepted():
    assert Poly("1:2", ring=DIRECT) == Poly(["1:2"], ring=DIRECT)
    assert Poly("1:2*x", ring=DIRECT) == Poly({1: "1:2"}, ring=DIRECT)


def test_parse_errors_mention_the_position():
    with pytest.raises(ValueError, match=r"at position 4"):
        Poly("1 + $")


def test_explicit_variable_must_not_clash_with_the_ring():
    with pytest.raises(ValueError):
        Poly("1 + a1", ring=MATRIX, var="a1")
    # An inferred variable never takes an element name; the element wins
    assert Poly("a1 + x", ring=MATRIX).var == "x"


def test_parse_needs_a_string():
    with pytest.raises(TypeError):
        Poly.parse([1, 2])


# ---------------- Round trips ----------------

def _roundtrip(p):
    assert Poly.parse(str(p), ring=p.ring, var=p.var) == p
    if len(p.var) == 1:                      # A one-letter variable is found in the text
        q = Poly(str(p), ring=p.ring)
        assert q == p
        assert q.is_constant() or q.var == p.var


@pytest.mark.parametrize("ring", FINITE_RINGS, ids=_id)
def test_roundtrip_exhaustive_low_degree(ring):
    # Every polynomial of degree <= 2, or <= 1 for the larger rings
    length = 3 if len(ring.elements) <= 6 else 2
    for coeffs in it.product(ring.elements, repeat=length):
        _roundtrip(Poly(list(coeffs), ring=ring))
        _roundtrip(Poly(list(coeffs), ring=ring, var="t"))


@pytest.mark.parametrize("ring", FINITE_RINGS, ids=_id)
def test_roundtrip_random_sparse(ring):
    rng = random.Random(7)
    for _ in range(60):
        terms = {rng.randint(0, 40): rng.choice(ring.elements) for _ in range(rng.randint(0, 6))}
        _roundtrip(Poly(terms, ring=ring))


def test_roundtrip_integers():
    rng = random.Random(11)
    for _ in range(300):
        terms = {rng.randint(0, 30): rng.randint(-10**12, 10**12) for _ in range(rng.randint(0, 8))}
        _roundtrip(Poly(terms))
        _roundtrip(Poly(terms, var="velocity_2"))


def test_roundtrip_after_arithmetic():
    p = Poly(["1", "2"], ring=Z4)
    q = Poly(["3", "0", "1"], ring=Z4)
    for r in (p * q, p + q, p ** 3, p(q), q - p):
        _roundtrip(r)
    m = Poly(["a1", 1, "a3"], ring=MATRIX)
    for r in (m * m, m + m, m(m)):
        _roundtrip(r)


def test_repr_still_evaluates():
    p = Poly([-2, -4, 1])
    assert eval(repr(p), {"Poly": Poly}) == p
    assert repr(p) == "Poly([-2, -4, 1])"   # repr is unchanged by the text format
