"""Tests for the coefficient rings QQ and RR, and for the rings of the optional
packages gint (ZI, QI) and hyprat (HyRing, HU)."""

import random
import subprocess
import sys
import types
from fractions import Fraction

import pytest

from finalg.poly import HU, QI, QQ, RR, ZI, ZZ, HyRing, Poly, infer_ring

F = Fraction


def _has(package, attribute):
    try:
        module = __import__(package)
    except ImportError:
        return False
    return hasattr(module, attribute)  # PyPI has an unrelated package named gint


needs_gint = pytest.mark.skipif(not _has("gint", "Zi"), reason="gaussian-integers not installed")
needs_hyprat = pytest.mark.skipif(not _has("hyprat", "Hy"), reason="hyprat not installed")


def _check_axioms(p, q, r):
    assert p + q == q + p
    assert (p + q) + r == p + (q + r)
    assert (p * q) * r == p * (q * r)
    assert p * (q + r) == p * q + p * r
    assert (p + q) * r == p * r + q * r
    assert p - q == p + (-q)
    assert (p - p).is_zero()


def _roundtrip(p):
    assert Poly.parse(str(p), ring=p.ring, var=p.var) == p
    if len(p.var) == 1:
        assert Poly(str(p), ring=p.ring) == p


def _random_polys(ring, make, count=40, seed=5):
    rng = random.Random(seed)
    return [Poly({rng.randint(0, 6): make(rng) for _ in range(rng.randint(0, 5))}, ring=ring)
            for _ in range(count)]


def _check_ring(ring, make):
    polys = _random_polys(ring, make)
    for p, q, r in zip(polys, polys[1:], polys[2:]):
        _check_axioms(p, q, r)
        _roundtrip(p)
        _roundtrip(Poly(dict(p.items()), ring=ring, var="t"))
    return polys


# ---------------- Laziness and missing packages ----------------

def test_importing_finalg_does_not_import_the_optional_packages():
    code = ("import sys, finalg, finalg.poly; "
            "assert 'gint' not in sys.modules and 'hyprat' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True)


def test_a_missing_package_gives_a_clear_error(monkeypatch):
    monkeypatch.setitem(sys.modules, "gint", None)       # Makes 'import gint' fail
    monkeypatch.setitem(sys.modules, "hyprat", None)
    with pytest.raises(ImportError, match="gaussian-integers"):
        ZI.zero
    with pytest.raises(ImportError, match="hyper_rationals"):
        HU.zero
    with pytest.raises(ImportError, match="hyper_rationals"):
        HyRing((-1, -1))


def test_the_unrelated_pypi_gint_is_detected(monkeypatch):
    monkeypatch.setitem(sys.modules, "gint", types.ModuleType("gint"))
    with pytest.raises(ImportError, match="unrelated package"):
        QI.zero


def test_ints_and_other_rings_never_import_the_optional_packages(monkeypatch):
    monkeypatch.setitem(sys.modules, "gint", None)
    monkeypatch.setitem(sys.modules, "hyprat", None)
    assert Poly([1, F(1, 2)]).ring == QQ
    assert Poly([1, 2.5]).ring == RR
    assert Poly([1, 2]).ring == ZZ


# ---------------- QQ ----------------

def test_rational_basics():
    p = Poly([F(1, 2), F(-3, 4), 2])
    assert p.ring == QQ and repr(p.ring) == "QQ"
    assert str(p) == "(1/2) - (3/4)*x + 2*x^2"          # Parentheses keep 1/2*x unambiguous
    assert p.latex() == r"\frac{1}{2} - \frac{3}{4}x + 2x^{2}"
    assert Poly("(1/2) - (3/4)*x + 2*x^2", ring=QQ) == p
    assert Poly("1/2 - 3/4*x + 2*x^2", ring=QQ) == p       # The parentheses are optional
    assert repr(p) == "Poly([Fraction(1, 2), Fraction(-3, 4), Fraction(2, 1)], ring=QQ)"
    assert eval(repr(p), {"Poly": Poly, "Fraction": Fraction, "QQ": QQ}) == p


def test_rational_arithmetic_is_exact():
    p = Poly([F(1, 3), F(1, 7)])
    assert (p * p) == Poly([F(1, 9), F(2, 21), F(1, 49)])
    assert p(F(21)) == F(1, 3) + 3
    assert Poly([1, 1], ring=QQ) * F(1, 2) == Poly([F(1, 2), F(1, 2)])
    with pytest.raises(TypeError):
        Poly([1, 1]) * F(1, 2)                        # An integer polynomial stays integer
    assert Poly([F(1, 2)]) == F(1, 2) and Poly([F(1, 2)]) != 0


def test_rational_text_variants():
    assert Poly("-1/2 + x", ring=QQ) == Poly([F(-1, 2), 1], ring=QQ)
    assert Poly("( - 3 / 4 )*x + 1", ring=QQ) == Poly([1, F(-3, 4)], ring=QQ)
    assert Poly("2/4", ring=QQ) == Poly([F(1, 2)], ring=QQ)
    with pytest.raises(ValueError):
        Poly("1/0", ring=QQ)
    with pytest.raises(ValueError):
        Poly("0.5", ring=QQ)


def test_rational_rings_reject_floats():
    with pytest.raises(TypeError, match="Fraction"):
        Poly([0.5], ring=QQ)
    with pytest.raises(TypeError):
        Poly([F(1, 2)]) + 0.5


def test_rational_axioms_and_round_trips():
    _check_ring(QQ, lambda rng: F(rng.randint(-20, 20), rng.randint(1, 9)))


# ---------------- RR ----------------

def test_float_basics():
    p = Poly([1.5, -2.0, 0.25])
    assert p.ring == RR and repr(p.ring) == "RR"
    assert str(p) == "1.5 - 2.0*x + 0.25*x^2"
    assert str(Poly([1.0, 1.0])) == "1.0 + x"
    assert str(Poly([0.0, 1e-05, -3e20])) == "1e-05*x - 3e+20*x^2"
    assert Poly([1, 2]).ring == ZZ and Poly([1, 2.0]).ring == RR
    assert Poly([1, 2.0])[0] == 1.0 and isinstance(Poly([1, 2.0])[0], float)
    assert p.latex() == "1.5 - 2.0x + 0.25x^{2}"
    assert Poly([1e-05, -3e20]).latex() == r"1\times 10^{-5} - 3\times 10^{20}x"
    assert eval(repr(p), {"Poly": Poly, "RR": RR}) == p


def test_float_text_round_trips_exactly():
    rng = random.Random(3)
    for _ in range(200):
        values = [rng.uniform(-1, 1) * 10 ** rng.randint(-30, 30) for _ in range(4)]
        _roundtrip(Poly(values))
    assert Poly("1 + 2.5*x + .5*x^2 + 3.*x^3 + 1e3*x^4 + 1E-3*x^5", ring=RR) == \
        Poly([1.0, 2.5, 0.5, 3.0, 1000.0, 0.001], ring=RR)


def test_float_text_errors():
    for text in ("1e400", "nan", "inf", "1..2", "1e"):
        with pytest.raises(ValueError):
            Poly(text, ring=RR)


def test_float_rejects_non_finite_and_exact_rationals():
    for bad in (float("nan"), float("inf"), -float("inf")):
        with pytest.raises(ValueError):
            Poly([bad])
    with pytest.raises(TypeError, match="float"):
        Poly([F(1, 2)], ring=RR)
    with pytest.raises(ValueError):
        Poly([10 ** 400], ring=RR)


def test_exact_and_inexact_are_not_mixed():
    with pytest.raises(TypeError, match="different rings"):
        Poly([F(1, 2), 1.5])
    with pytest.raises(ValueError, match="different rings"):
        Poly([F(1, 2)]) + Poly([1.5])


def test_float_axioms_hold_for_exactly_representable_values():
    # Multiples of 1/4 are exact in binary floating point, so no rounding happens
    _check_ring(RR, lambda rng: rng.randint(-16, 16) / 4)


def test_float_evaluation():
    assert Poly([1.0, 0.5])(3.0) == 2.5
    assert Poly([1, 2.0])(2) == 5.0


# ---------------- ZI and QI ----------------

def _gint():
    import gint
    return gint


@needs_gint
def test_gaussian_integers_basics():
    Zi = _gint().Zi
    p = Poly([Zi(1, 2), 3, Zi(0, 3), Zi(-3), Zi(0, -1), Zi(1, -1)])
    assert p.ring == ZI and repr(p.ring) == "ZI"
    assert str(p) == "(1+2j) + 3*x + (3j)*x^2 + (-3)*x^3 + (-1j)*x^4 + (1-1j)*x^5"
    assert p.latex() == "(1+2j) + 3x + (3j)x^{2} + (-3)x^{3} + (-1j)x^{4} + (1-1j)x^{5}"
    assert Poly(str(p), ring=ZI) == p
    assert Poly([Zi(0, 1), 1])(Zi(0, 1)) == Zi(0, 2)
    assert Poly([Zi(1, 1), 1]) ** 2 == Poly([Zi(0, 2), Zi(2, 2), 1])
    assert Poly([1, 1]).ring == ZZ              # plain ints stay integer polynomials


@needs_gint
def test_gaussian_text_forms():
    Zi = _gint().Zi
    assert Poly("(1+2j) + (j)*x", ring=ZI) == Poly([Zi(1, 2), Zi(0, 1)])
    assert Poly("( 1 + 2j ) + 3*x", ring=ZI) == Poly([Zi(1, 2), 3])
    assert Poly("(-3) + (-j)*x", ring=ZI) == Poly([-3, Zi(0, -1)])
    for bad in ("(1/2) + x", "(1+2j", "(1 2j)", "(1+2j)x", "1+2j + x"):
        with pytest.raises(ValueError):
            Poly(bad, ring=ZI)


@needs_gint
def test_gaussian_rationals_basics():
    Zi, Qi = _gint().Zi, _gint().Qi
    p = Poly([Qi(F(1, 2), F(3, 4)), Zi(1, 1), F(-1, 2), 0, Qi(F(1, 2), 0)])
    assert p.ring == QI and repr(p.ring) == "QI"
    assert str(p) == "(1/2+3/4j) + (1+1j)*x + (-1/2)*x^2 + (1/2)*x^4"
    assert p.latex() == (r"(\frac{1}{2}+\frac{3}{4}j) + (1+1j)x + (-\frac{1}{2})x^{2}"
                         r" + \frac{1}{2}x^{4}")
    assert Poly(str(p), ring=QI) == p
    assert Poly("1/2 + x", ring=QI) == Poly([F(1, 2), 1], ring=QI)


@needs_gint
def test_gaussian_rings_are_exact_and_collapse_to_integers():
    Zi, Qi = _gint().Zi, _gint().Qi
    p = Poly([Qi(F(1, 2), F(1, 2)), 1], ring=QI)
    q = p * p                              # (1/2 + 1/2j + x)^2
    assert q[0] == Qi(0, F(1, 2)) and isinstance(q[1], (Zi, Qi)) and q[1] == Zi(1, 1)
    assert (p * Poly([Qi(F(1, 2), F(-1, 2)), 1], ring=QI))[0] == F(1, 2)


@needs_gint
def test_gaussian_integer_polynomial_rejects_fractions():
    Qi = _gint().Qi
    with pytest.raises(ValueError):
        Poly([Qi(F(1, 2), 0)], ring=ZI)
    with pytest.raises(TypeError):
        Poly([1.5], ring=ZI)
    with pytest.raises(ValueError):
        Poly([1], var="j", ring=ZI)         # j is the unit symbol


@needs_gint
def test_gaussian_ring_inference():
    Zi, Qi = _gint().Zi, _gint().Qi
    assert Poly([Zi(1, 1), 2]).ring == ZI
    assert Poly([Zi(1, 1), Qi(F(1, 2), 0)]).ring == QI
    assert Poly([Zi(1, 1), F(1, 2)]).ring == QI         # a Fraction needs the rationals
    assert Poly([F(1, 2), 2]).ring == QQ
    with pytest.raises(TypeError, match="different rings"):
        Poly([Zi(1, 1), 1.5])


@needs_gint
def test_gaussian_scalars_and_evaluation():
    Zi, Qi = _gint().Zi, _gint().Qi
    p = Poly([Zi(1, 1), 1, Zi(0, 1)], ring=ZI)
    assert p * 2 == 2 * p == Poly([Zi(2, 2), 2, Zi(0, 2)], ring=ZI)
    assert p * Zi(0, 1) == Poly([Zi(-1, 1), Zi(0, 1), -1], ring=ZI)
    assert p(Zi(0, 1)) == Zi(1, 1) + Zi(0, 1) + Zi(0, 1) * Zi(-1, 0)
    assert Poly(dict(p.items()), ring=QI)(Qi(F(1, 2), 0)) == \
        Zi(1, 1) + F(1, 2) + Zi(0, 1) * F(1, 4)


@needs_gint
def test_gaussian_axioms_and_round_trips():
    Zi, Qi = _gint().Zi, _gint().Qi
    _check_ring(ZI, lambda rng: Zi(rng.randint(-9, 9), rng.randint(-9, 9)))
    _check_ring(QI, lambda rng: Qi(F(rng.randint(-9, 9), rng.randint(1, 5)),
                                   F(rng.randint(-9, 9), rng.randint(1, 5))))


@needs_gint
def test_gaussian_polynomials_pickle_and_copy():
    import copy
    import pickle
    p = Poly([_gint().Zi(1, 2), 3])
    assert pickle.loads(pickle.dumps(p)) == p and copy.deepcopy(p) == p


# ---------------- HyRing and HU ----------------

def _hy():
    import hyprat
    return hyprat


@needs_hyprat
def test_hurwitz_basics():
    Hu = _hy().Hu
    p = Poly([Hu(1, 2, 3, 4), Hu.from_doubled(1, 1, 1, 1), 2])
    assert p.ring == HU and repr(p.ring) == "HU"
    assert str(p) == "(1+2i+3j+4k) + (1/2+1/2i+1/2j+1/2k)*x + (2)*x^2"
    assert p.latex() == (r"(1+2i+3j+4k) + (\frac{1}{2}+\frac{1}{2}i+\frac{1}{2}j+\frac{1}{2}k)x"
                         r" + 2x^{2}")
    assert Poly(str(p), ring=HU) == p
    assert not HU.is_commutative
    assert Poly([Hu(0, 1), 1]) * Poly([Hu(0, 0, 1), 1]) != Poly([Hu(0, 0, 1), 1]) * Poly([Hu(0, 1), 1])


@needs_hyprat
def test_hurwitz_integers_do_not_include_proper_fractions():
    Hu = _hy().Hu
    with pytest.raises(ValueError):
        Poly([F(1, 2)], ring=HU)
    assert Poly([F(4, 2)], ring=HU) == Poly([2], ring=HU)
    with pytest.raises(ValueError):
        Poly("(1/3)", ring=HU)
    assert Poly([_hy().Hy(Hu(1, 1).to_hy().real, Hu(1, 1).to_hy().imag)], ring=HU) == Poly([Hu(1, 1)])


@needs_hyprat
def test_hy_rings_and_signatures():
    Hy = _hy().Hy
    quaternions = HyRing((-1, -1))
    complex_numbers = HyRing((-1,))
    split_complex = HyRing((1,))
    assert quaternions.is_commutative is False and complex_numbers.is_commutative
    assert repr(quaternions) == "HyRing(signs=(-1, -1))"
    assert HyRing((F(-1), -1)) == quaternions and hash(HyRing((F(-1), -1))) == hash(quaternions)
    assert quaternions != complex_numbers != split_complex
    assert split_complex.reserves("j") and quaternions.reserves("k") and not quaternions.reserves("x")
    p = Poly([Hy(1, 2), Hy(F(1, 2), 3)])
    assert p.ring == complex_numbers
    assert Poly([Hy(1, 2, mu=1), 1]).ring == split_complex
    with pytest.raises(ValueError, match="associative"):
        HyRing((-1, -1, -1))
    with pytest.raises(ValueError):
        HyRing((0,))
    with pytest.raises(ValueError):
        Poly([Hy.units(3)["1"]])                    # octonions are not associative
    with pytest.raises(TypeError, match="different rings"):
        Poly([Hy(1, 2), Hy(1, 2, mu=1)])


@needs_hyprat
def test_quaternion_text_forms_and_the_hyprat_ambiguity():
    Hy = _hy().Hy
    q = HyRing((-1, -1))
    j = Hy.units(2)["j"]
    # str of the quaternion j is (j), which Hy.parse would read as the complex unit
    assert str(j) == "(j)" and Hy.parse("(j)") != j
    assert Poly("(j)*x", ring=q)[1] == j
    assert Poly("(1+2i+3j+4k) + (-j)*x", ring=q) == Poly([Hy.from_array([1, 2, 3, 4]),
                                                          -j], ring=q)
    for bad in ("(1+2m)", "(1 2i)", "(1+2k", "()", "(1++2i)", "(+)"):
        with pytest.raises(ValueError):
            Poly(bad, ring=q)
    assert Poly("(1/2+1/2i) + 3*x", ring=q)[1] == 3 * q.one


@needs_hyprat
def test_quaternion_polynomials_are_noncommutative():
    Hy = _hy().Hy
    u = Hy.units(2)
    a, b = Poly([u["i"], 1]), Poly([u["j"], 1])
    assert a * b != b * a
    assert str(a * b) == "(k) + (i+j)*x + x^2" and str(b * a) == "(-k) + (i+j)*x + x^2"
    assert Poly([u["i"]]) * u["j"] == Poly([u["k"]])
    assert u["j"] * Poly([u["i"]]) == Poly([-u["k"]])         # The scalar keeps its side
    p = Poly([u["i"], u["j"], 1])
    assert p.evaluate(u["k"], coefficients="left") != p.evaluate(u["k"], coefficients="right")


@needs_hyprat
def test_hy_ring_inference_and_joins():
    Hy, Hu = _hy().Hy, _hy().Hu
    q = HyRing((-1, -1))
    assert Poly([Hu(1, 1), 2]).ring == HU
    assert Poly([Hu(1, 1), F(1, 2)]).ring == q          # Hurwitz integers with fractions
    assert Poly([Hu(1, 1), Hy.units(2)["i"]]).ring == q
    assert Poly([Hy.units(2)["i"], F(1, 2), 1]).ring == q
    assert Poly([Hy(1, 2), 3, F(1, 2)]).ring == HyRing((-1,))
    assert Poly([Hu(1, 1), F(1, 2)])[0] == Hu(1, 1).to_hy()
    with pytest.raises(TypeError, match="different rings"):
        Poly([Hu(1, 1), Hy(1, 2)])                       # rank 1 and rank 2


@needs_hyprat
@needs_gint
def test_gaussian_and_hurwitz_coefficients_do_not_mix_silently():
    with pytest.raises(TypeError, match="different rings"):
        Poly([_gint().Zi(1, 1), _hy().Hu(1, 1)])


@needs_hyprat
def test_hy_axioms_and_round_trips():
    Hy, Hu = _hy().Hy, _hy().Hu
    _check_ring(HyRing((-1,)), lambda rng: Hy(F(rng.randint(-9, 9), rng.randint(1, 4)),
                                             F(rng.randint(-9, 9), rng.randint(1, 4))))
    _check_ring(HyRing((1,)), lambda rng: Hy(rng.randint(-9, 9), rng.randint(-9, 9), mu=1))
    _check_ring(HyRing((-1, -1)), lambda rng: Hy.random(2, seed=rng.randint(0, 10 ** 6)))
    _check_ring(HyRing((1, -1)), lambda rng: Hy.from_array(
        [rng.randint(-5, 5) for _ in range(4)], signs=(1, -1)))
    _check_ring(HU, lambda rng: Hu(*[rng.randint(-9, 9) for _ in range(4)]))
    _check_ring(HU, lambda rng: Hu.from_doubled(*[2 * rng.randint(-3, 3) + 1 for _ in range(4)]))


MALFORMED = ["1 2j", "1 2", "3 j", "k L", "1+", "+", "-", "--1", "1++2j", "1+-2j", "()", "( )", "(1 2j)", "(1+)",
             "1 / 2", "1/ 2", "1 /2", "1 / 2 + j", "3/4 - 1 / 2j", "1\t/2"]


@needs_hyprat
@pytest.mark.parametrize("signs", [(-1,), (1,), (-1, -1), (1, -1), None])   # None: HU
def test_hy_rings_reject_malformed_element_text(signs):
    ring = HU if signs is None else HyRing(signs)      # Built here: HyRing needs hyprat
    for text in MALFORMED:
        with pytest.raises(ValueError):
            ring.parse(text)
        with pytest.raises(ValueError):
            Poly(text, ring=ring)


@needs_hyprat
def test_hy_rings_do_not_close_up_white_space_inside_an_exponent():
    # '1e - 3' must not become the number 1e-3; exponents need hyprat >= the version
    # whose Hy.parse reads them, so only the rejection is tested for every version
    for ring in (HyRing((-1,)), HyRing((-1, -1)), HU):
        for text in ["1e - 3", "1e- 3j", "1e -3", "2E + 1j", "1 + 2e - 1j"]:
            with pytest.raises(ValueError):
                ring.parse(text)
            with pytest.raises(ValueError):
                Poly(f"({text})*x", ring=ring)


def _reads_exponents():
    try:
        return _hy().Hy.parse("1e3") == 1000      # Older versions: e3, or an error
    except ValueError:
        return False


@needs_hyprat
def test_hy_rings_read_decimals_and_exponents_when_hyprat_does():
    Hy = _hy().Hy
    if not _reads_exponents():
        pytest.skip("this hyprat does not read exponent notation")
    complex_numbers, quaternions = HyRing((-1,)), HyRing((-1, -1))
    assert complex_numbers.parse("1.5e-3+2e1j") == Hy("3/2000", "20")
    assert Poly("(1e3)*x + (2e-1j)", ring=complex_numbers) == Poly(
        [Hy(0, F(1, 5)), Hy(1000, 0)], ring=complex_numbers)
    assert quaternions.parse("1.5e-1i+2E1k") == Hy.from_array([0, F(3, 20), 0, 20])
    assert quaternions.parse("0.5+1.5j") == Hy.from_array([F(1, 2), 0, F(3, 2), 0])
    try:
        hu_reads_exponents = _hy().Hu.parse("1e1") == 10
    except ValueError:
        hu_reads_exponents = False
    if hu_reads_exponents:                                  # Hu.parse reads them from a later hyprat
        assert HU.parse("1e1+2e0i") == _hy().Hu(10, 2, 0, 0)


@needs_hyprat
def test_quaternion_text_is_read_at_rank_2_for_every_signature():
    Hy = _hy().Hy
    for signs in [(-1, -1), (1, -1), (-1, 1), (1, 1)]:
        ring = HyRing(signs)
        for text in ["j", "-j", "3/2j", "i+j+k", "1+2i+3j+4k", "2i", "-k+1/2"]:
            value = ring.parse(text)
            assert value.rank == 2 and tuple(value.signs) == tuple(F(x) for x in signs)
            assert ring.parse(str(value)[1:-1]) == value         # str writes (j), not the complex unit
        assert ring.parse("j") == Hy.from_array([0, 0, 1, 0], signs=signs)
    assert HyRing((-1,)).parse("j") == Hy.from_array([0, 1], signs=(-1,))


@needs_hyprat
def test_a_hyprat_that_cannot_read_text_at_a_rank_is_refused(monkeypatch):
    import hyprat
    from finalg.poly import hyprat_rings

    class Old:           # Looks like hyprat 0.2.0: Hy.parse reads the rank off the text
        class Hy:
            @staticmethod
            def parse(text, signs=None):
                raise ValueError("signs are too long for the text")

    monkeypatch.setitem(sys.modules, "hyprat", Old)
    monkeypatch.setattr(hyprat_rings, "_CHECKED", [])
    with pytest.raises(ImportError, match="too old"):
        hyprat_rings._hyprat()
    assert hyprat is not Old


@needs_hyprat
def test_hy_rings_accept_ordinary_spacing():
    complex_numbers, quaternions = HyRing((-1,)), HyRing((-1, -1))
    for text in ["1 + 2j", " 1 - j ", "-j", "1/2 + 3/4j", "3/4"]:
        assert complex_numbers.parse(text) == complex_numbers.parse(text.replace(" ", "")), text
    for text in ["1 + 2i + 3j + 4k", "-k", "1/2 - j"]:
        assert quaternions.parse(text) == quaternions.parse(text.replace(" ", "")), text
    assert HU.parse("1 + i") == HU.parse("1+i")
    assert Poly("(1 + 2j)*x", ring=complex_numbers) == Poly("(1+2j)*x", ring=complex_numbers)
    assert Poly("(1 + 2j) + (3 - j)*x", ring=complex_numbers) == Poly("(1+2j) + (3-j)*x", ring=complex_numbers)


@needs_hyprat
def test_poly_text_with_malformed_hy_coefficient_is_rejected():
    for ring in (HyRing((-1,)), HyRing((-1, -1)), HU):
        for text in ["(1 2j)", "(1+)*x", "(--1)", "(3 j)*x^2"]:
            with pytest.raises(ValueError):
                Poly(text, ring=ring)


@needs_hyprat
@pytest.mark.parametrize("signs", [(-1,), (1,), (-1, -1), (1, -1), (-1, 1), (1, 1)])
def test_hy_polynomials_pickle_and_copy(signs):
    import copy
    import pickle
    ring = HyRing(signs)
    rng = random.Random(len(signs) + int(signs[0]))
    Hy = _hy().Hy
    p = Poly([Hy.from_array([F(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(2 ** len(signs))],
                            signs=signs) for _ in range(4)], ring=ring)
    zero = Poly([], ring=ring)
    for q in (p, zero, p * p, p + p):
        for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
            r = pickle.loads(pickle.dumps(q, protocol))
            assert r == q and r.ring == ring and str(r) == str(q) and hash(r) == hash(q)
        assert copy.copy(q) == q and copy.deepcopy(q) == q
        assert copy.deepcopy([q, {"k": q}]) == [q, {"k": q}]
    # The unpickled ring is the same ring, so polynomials from different pickles still combine
    assert pickle.loads(pickle.dumps(p)) + p == p + p
    assert pickle.loads(pickle.dumps(ring)) == ring and hash(pickle.loads(pickle.dumps(ring))) == hash(ring)


@needs_hyprat
def test_hurwitz_polynomials_pickle_and_copy():
    import copy
    import pickle
    p = Poly([_hy().Hu(1, 2, 3, 4), 1])
    assert pickle.loads(pickle.dumps(p)) == p and copy.deepcopy(p) == p


# ---------------- Phase 4: division, derivative, from_roots ----------------

def _check_division(ring, make, units, count=30, seed=17):
    rng = random.Random(seed)
    for _ in range(count):
        d = Poly({**{i: make(rng) for i in range(rng.randint(0, 3))}, 3: rng.choice(units)}, ring=ring)
        d = Poly(dict(d.items()), ring=ring)
        p = _random_polys(ring, make, 1, seed=rng.randint(0, 999))[0]
        for side in ("right", "left"):
            q, r = p.divmod(d, side=side)
            assert r.degree < d.degree
            assert (q * d + r if side == "right" else d * q + r) == p
        assert divmod(p, d) == p.divmod(d)


def test_qq_and_rr_division():
    p, d = Poly([F(1, 2), 1, 3]), Poly([1, F(2, 3)])
    assert QQ.inverse(F(2, 3)) == F(3, 2) and QQ.inverse(0) is None
    q, r = divmod(p, d)
    assert q * d + r == p and r.degree < 1
    assert p // Poly([F(1, 2)], ring=QQ) == Poly([1, 2, 6], ring=QQ)       # constants divide exactly
    pr = Poly([1.5, -2.0, 4.0])
    q, r = divmod(pr, Poly([0.1, 3.0]))
    assert r.degree < 1 and abs((q * Poly([0.1, 3.0]) + r - pr)(1.7)) < 1e-9
    assert Poly([1.0, 2.0]) // Poly([3.0]) == Poly([1 / 3, 2 / 3])
    assert RR.inverse(0.0) is None and RR.inverse(4.0) == 0.25 and RR.inverse(5e-324) is None
    with pytest.raises(ZeroDivisionError):
        pr // Poly([0.0])


def test_qq_derivative_and_from_roots():
    assert Poly([F(1, 2), F(1, 3), 1]).derivative() == Poly([F(1, 3), 2])
    p = Poly.from_roots([F(1, 2), F(-1, 3)])
    assert p.ring == QQ and p(F(1, 2)) == 0 and p(F(-1, 3)) == 0
    r = Poly.from_roots([0.5, 2.0])
    assert r.ring == RR and abs(r(0.5)) < 1e-12 and abs(r(2.0)) < 1e-12


@needs_gint
def test_gaussian_division():
    Zi = _gint().Zi
    I = Zi(0, 1)
    assert ZI.inverse(Zi(2)) is None and ZI.inverse(I) == -I and ZI.inverse(Zi(0)) is None
    assert QI.inverse(Zi(2)) is not None and ZI.is_unit(Zi(1)) and not ZI.is_unit(Zi(1, 1))
    _check_division(ZI, lambda rng: Zi(rng.randint(-3, 3), rng.randint(-3, 3)), [Zi(1), -Zi(1), I, -I])
    p = Poly([Zi(1, 2), 3, Zi(0, 3)])
    q, r = divmod(p, Poly([I, 1]))
    assert q * Poly([I, 1]) + r == p
    with pytest.raises(ValueError):
        p // Poly([Zi(1, 1), 1, Zi(2)])             # leading Zi(2) is not a unit
    Qi = _gint().Qi
    d = Poly([1, Qi(1, 1)], ring=QI)
    q, r = divmod(Poly([1, 2, 3], ring=QI), d)
    assert q * d + r == Poly([1, 2, 3], ring=QI)


@needs_gint
def test_gaussian_derivative_and_from_roots():
    Zi = _gint().Zi
    assert Poly([Zi(1, 1), Zi(0, 1), Zi(2)]).derivative() == Poly([Zi(0, 1), Zi(4)])
    p = Poly.from_roots([Zi(0, 1), Zi(1, 1)])
    assert p.ring == ZI and p(Zi(0, 1)) == 0 and p(Zi(1, 1)) == 0


@needs_hyprat
def test_hyprat_division_quaternions_noncommutative():
    hy = _hy()
    ring = HyRing((-1, -1))
    Hy = hy.Hy

    def make(rng):
        return Hy.from_array([rng.randint(-2, 2) for _ in range(4)])

    units = [Hy.from_array(c) for c in ([1, 0, 0, 0], [0, 1, 0, 0], [1, 1, 0, 0], [2, 1, 3, 1])]
    _check_division(ring, make, units)
    assert ring.inverse(Hy.from_array([0, 0, 0, 0])) is None
    a = Hy.from_array([1, 2, 3, 4])
    assert a * ring.inverse(a) == ring.one and ring.inverse(a) * a == ring.one
    # left and right division differ for a noncommutative ring
    p = Poly([Hy.from_array([1, 2, 0, 1]), Hy.from_array([0, 1, 1, 0]), Hy.from_array([1, 0, 1, 2])], ring=ring)
    d = Poly([Hy.from_array([0, 1, 0, 0]), Hy.from_array([0, 0, 1, 0])], ring=ring)
    assert p.divmod(d) != p.divmod(d, side="left")
    # from_roots follows the order given; the last root is a root under left evaluation
    i, j = Hy.from_array([0, 1, 0, 0]), Hy.from_array([0, 0, 1, 0])
    f = Poly.from_roots([i, j], ring=ring)
    assert f == (Poly.variable(ring) - i) * (Poly.variable(ring) - j)
    assert f.evaluate(j, coefficients="left") == 0
    assert Poly([i, j, 1], ring=ring).derivative() == Poly([j, 2], ring=ring)


@needs_hyprat
def test_hyprat_split_algebra_zero_divisors_are_not_units():
    hy = _hy()
    split = HyRing((1,))
    Hy = hy.Hy
    zd = Hy.parse("1+j", signs=(1,))                 # (1+j)(1-j) = 0 in the split-complex numbers
    assert split.inverse(zd) is None and not split.is_unit(zd)
    p = Poly([1, 2, zd], ring=split)
    with pytest.raises(ValueError):
        Poly([1, 1, 1], ring=split) // p
    assert split.is_unit(Hy.parse("2", signs=(1,)))


@needs_hyprat
def test_hurwitz_division():
    hy = _hy()
    Hu = hy.Hu
    assert HU.inverse(Hu(0, 1, 0, 0)) == Hu(0, 1, 0, 0).conjugate()
    assert HU.inverse(Hu(1, 1, 0, 0)) is None and HU.inverse(Hu(2, 0, 0, 0)) is None
    half = Hu(F(1, 2), F(1, 2), F(1, 2), F(1, 2))
    assert HU.inverse(half) == half.conjugate() and half * HU.inverse(half) == HU.one

    def make(rng):
        return Hu(rng.randint(-2, 2), rng.randint(-2, 2), rng.randint(-2, 2), rng.randint(-2, 2))

    _check_division(HU, make, [Hu(1, 0, 0, 0), Hu(0, 1, 0, 0), half, Hu(0, 0, -1, 0)])
    with pytest.raises(ValueError):
        Poly([1, 2, 3], ring=HU) // Poly([1, Hu(2, 0, 0, 0)], ring=HU)
