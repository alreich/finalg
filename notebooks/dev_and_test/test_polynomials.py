"""
@author: Alfred J. Reich

"""

from unittest import TestCase
from polynomials import *


class TestPolynomials(TestCase):

    # def setUp(self) -> None:
    #     pass

    # def test_power_1(self):
    #     self.assertEqual(power(2, 3), 8)

    # def test_parse_term_1(self):
    #     self.assertEqual(parse_term_str('-3x^4', 'x'), Term(-3, 4))
    #
    # def test_parse_term_2(self):
    #     self.assertEqual(parse_term_str('x^4', 'x'), Term(1, 4))
    #
    # def test_parse_term_3a(self):
    #     self.assertEqual(parse_term_str('x', 'x'), Term(1, 1))
    #
    # def test_parse_term_3b(self):
    #     self.assertEqual(parse_term_str('+x', 'x'), Term(1, 1))
    #
    # def test_parse_term_3c(self):
    #     self.assertEqual(parse_term_str('-x', 'x'), Term(-1, 1))
    #
    # def test_parse_term_4a(self):
    #     self.assertEqual(parse_term_str('3x', 'x'), Term(3, 1))
    #
    # def test_parse_term_4b(self):
    #     self.assertEqual(parse_term_str('-3x', 'x'), Term(-3, 1))
    #
    # def test_parse_term_4c(self):
    #     self.assertEqual(parse_term_str('+3x', 'x'), Term(3, 1))
    #
    # def test_parse_term_4d(self):
    #     self.assertEqual(parse_term_str('+3y', 'y'), Term(3, 1, 'y'))

    def test_parse_term(self):
        self.assertEqual(parse_term_str('-5', 'x'), Term(-5, 0))
        self.assertEqual(parse_term_str('-1', 'x'), Term(-1, 0))
        self.assertEqual(parse_term_str('+0', 'x'), Term(0, 0))
        self.assertEqual(parse_term_str('+1', 'x'), Term(1, 0))
        self.assertEqual(parse_term_str('+5', 'x'), Term(5, 0))
        # self.assertEqual(parse_term_str('+(-2+3j)', 'x'), Term((-2 + 3j), 0))
        self.assertEqual(parse_term_str('-5x', 'x'), Term(-5, 1))
        self.assertEqual(parse_term_str('-x', 'x'), Term(-1, 1))
        ## self.assertEqual(parse_term_str('+0', 'x'), Term(0, 1))
        self.assertEqual(parse_term_str('+x', 'x'), Term(1, 1))
        self.assertEqual(parse_term_str('+5x', 'x'), Term(5, 1))
        # self.assertEqual(parse_term_str('+(-2+3j)x', 'x'), Term((-2 + 3j), 1))
        self.assertEqual(parse_term_str('-5x^3', 'x'), Term(-5, 3))
        self.assertEqual(parse_term_str('-x^3', 'x'), Term(-1, 3))
        ## self.assertEqual(parse_term_str('+0', 'x'), Term(0, 3))
        self.assertEqual(parse_term_str('+x^3', 'x'), Term(1, 3))
        self.assertEqual(parse_term_str('+5x^3', 'x'), Term(5, 3))
        # self.assertEqual(parse_term_str('+(-2+3j)x^3', 'x'), Term((-2 + 3j), 3))
        self.assertEqual(parse_term_str('-5', 'y'), Term(-5, 0, 'y'))
        self.assertEqual(parse_term_str('-1', 'y'), Term(-1, 0, 'y'))
        self.assertEqual(parse_term_str('+0', 'y'), Term(0, 0, 'y'))
        self.assertEqual(parse_term_str('+1', 'y'), Term(1, 0, 'y'))
        self.assertEqual(parse_term_str('+5', 'y'), Term(5, 0, 'y'))
        # self.assertEqual(parse_term_str('+(-2+3j)', 'y'), Term((-2 + 3j), 0, 'y'))
        self.assertEqual(parse_term_str('-5y', 'y'), Term(-5, 1, 'y'))
        self.assertEqual(parse_term_str('-y', 'y'), Term(-1, 1, 'y'))
        ## self.assertEqual(parse_term_str('+0', 'y'), Term(0, 1, 'y'))
        self.assertEqual(parse_term_str('+y', 'y'), Term(1, 1, 'y'))
        self.assertEqual(parse_term_str('+5y', 'y'), Term(5, 1, 'y'))
        # self.assertEqual(parse_term_str('+(-2+3j)y', 'y'), Term((-2 + 3j), 1, 'y'))
        self.assertEqual(parse_term_str('-5y^3', 'y'), Term(-5, 3, 'y'))
        self.assertEqual(parse_term_str('-y^3', 'y'), Term(-1, 3, 'y'))
        ## self.assertEqual(parse_term_str('+0', 'y'), Term(0, 3, 'y'))
        self.assertEqual(parse_term_str('+y^3', 'y'), Term(1, 3, 'y'))
        self.assertEqual(parse_term_str('+5y^3', 'y'), Term(5, 3, 'y'))
        # self.assertEqual(parse_term_str('+(-2+3j)y^3', 'y'), Term((-2 + 3j), 3, 'y'))

    def test_term_string(self):
        self.assertEqual(str(Term(-5, 0)), '-5')
        self.assertEqual(str(Term(-1, 0)), '-1')
        self.assertEqual(str(Term(0, 0)), '+0')
        self.assertEqual(str(Term(1, 0)), '+1')
        self.assertEqual(str(Term(5, 0)), '+5')
        self.assertEqual(str(Term((-2 + 3j), 0)), '+(-2+3j)')
        self.assertEqual(str(Term(-5, 1)), '-5x')
        self.assertEqual(str(Term(-1, 1)), '-x')
        self.assertEqual(str(Term(0, 1)), '+0')
        self.assertEqual(str(Term(1, 1)), '+x')
        self.assertEqual(str(Term(5, 1)), '+5x')
        self.assertEqual(str(Term((-2 + 3j), 1)), '+(-2+3j)x')
        self.assertEqual(str(Term(-5, 3)), '-5x^3')
        self.assertEqual(str(Term(-1, 3)), '-x^3')
        self.assertEqual(str(Term(0, 3)), '+0')
        self.assertEqual(str(Term(1, 3)), '+x^3')
        self.assertEqual(str(Term(5, 3)), '+5x^3')
        self.assertEqual(str(Term((-2 + 3j), 3)), '+(-2+3j)x^3')
        self.assertEqual(str(Term(-5, 0, 'y')), '-5')
        self.assertEqual(str(Term(-1, 0, 'y')), '-1')
        self.assertEqual(str(Term(0, 0, 'y')), '+0')
        self.assertEqual(str(Term(1, 0, 'y')), '+1')
        self.assertEqual(str(Term(5, 0, 'y')), '+5')
        self.assertEqual(str(Term((-2 + 3j), 0, 'y')), '+(-2+3j)')
        self.assertEqual(str(Term(-5, 1, 'y')), '-5y')
        self.assertEqual(str(Term(-1, 1, 'y')), '-y')
        self.assertEqual(str(Term(0, 1, 'y')), '+0')
        self.assertEqual(str(Term(1, 1, 'y')), '+y')
        self.assertEqual(str(Term(5, 1, 'y')), '+5y')
        self.assertEqual(str(Term((-2 + 3j), 1, 'y')), '+(-2+3j)y')
        self.assertEqual(str(Term(-5, 3, 'y')), '-5y^3')
        self.assertEqual(str(Term(-1, 3, 'y')), '-y^3')
        self.assertEqual(str(Term(0, 3, 'y')), '+0')
        self.assertEqual(str(Term(1, 3, 'y')), '+y^3')
        self.assertEqual(str(Term(5, 3, 'y')), '+5y^3')
        self.assertEqual(str(Term((-2 + 3j), 3, 'y')), '+(-2+3j)y^3')

    def test_parse_polynomial_1(self):
        poly_str = '-2 -4x +7x^2 -3x^4'
        result = [Term(-2, 0), Term(-4, 1), Term(7, 2), Term(-3, 4)]
        self.assertEqual(parse_polynomial(poly_str, 'x'), result)

    def test_combine_like_terms_1(self):
        test_terms_1 = [Term(7, 2), Term(-2, 0), Term(-4, 1), Term(-3, 1), Term(5, 0)]
        result = [Term(3, 0), Term(-7, 1), Term(7, 2)]
        self.assertEqual(combine_like_terms(test_terms_1), result)

    def test_terms_equal(self):
        self.assertEqual(Term(-3, 4), Term(-3, 4))

    def test_polynomial_1(self):
        coeffs = [-2, -4, 7, 0, -3]
        p = Poly(coeffs)
        result = [Term(-2,0), Term(-4,1), Term(7,2), Term(-3,4)]
        self.assertEqual(p.terms, result)
