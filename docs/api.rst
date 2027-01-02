API Reference
=============

This page documents the public modules of the ``finalg`` package. Each
module below corresponds to one file under ``src/finalg/``.

Core algebra classes
---------------------

.. automodule:: finalg.finite_algebra_ABC
   :members:

.. automodule:: finalg.finite_composite_algebra_ABC
   :members:

.. automodule:: finalg.magma
   :members:

.. automodule:: finalg.semigroup
   :members:

.. automodule:: finalg.monoid
   :members:

.. automodule:: finalg.quasigroup_and_loop
   :members:

.. automodule:: finalg.group
   :members:

.. automodule:: finalg.ring
   :members:

.. automodule:: finalg.field
   :members:

.. automodule:: finalg.module
   :members:

.. automodule:: finalg.vector_space
   :members:

Supporting structures
----------------------

.. automodule:: finalg.cayley_table
   :members:
   :undoc-members:

.. automodule:: finalg.finite_operator
   :members:

.. automodule:: finalg.element
   :members:

.. automodule:: finalg.permutation
   :members:

.. automodule:: finalg.abstract_matrix
   :members:

Polynomials
-----------

.. automodule:: finalg.poly

The ring instances below are importable from ``finalg.poly``.

.. py:currentmodule:: finalg.poly

.. py:data:: ZZ

   The integers (an :class:`~finalg.poly.rings.IntegerRing`).

.. py:data:: QQ

   The rationals (a :class:`~finalg.poly.rings.RationalRing`).

.. py:data:: RR

   Floating-point numbers (a :class:`~finalg.poly.rings.FloatRing`).

.. py:data:: ZI

   The Gaussian integers (a :class:`~finalg.poly.gint_rings.ZiRing`; requires gint).

.. py:data:: QI

   The Gaussian rationals (a :class:`~finalg.poly.gint_rings.QiRing`; requires gint).

.. py:data:: HU

   The Hurwitz integers (a :class:`~finalg.poly.hyprat_rings.HuRing`; requires hyprat).

.. automodule:: finalg.poly.polynomial
   :members:
   :undoc-members:

.. automodule:: finalg.poly.rings
   :members:

.. automodule:: finalg.poly.text
   :members:

.. automodule:: finalg.poly.finalg_ring
   :members:

.. automodule:: finalg.poly.gint_rings
   :members:

.. automodule:: finalg.poly.hyprat_rings
   :members:
   :undoc-members:

.. automodule:: finalg.poly.convert
   :members:

.. automodule:: finalg.poly.polyalg
   :members:

.. automodule:: finalg.poly.quotient
   :members:

Construction & utilities
--------------------------

.. automodule:: finalg.make_finite_algebra
   :members:

.. automodule:: finalg.algebra_generators
   :members:

.. automodule:: finalg.group_construction
   :members:

.. automodule:: finalg.group_catalog
   :members:

.. automodule:: finalg.sympy_interop
   :members:

.. automodule:: finalg.about_subalgebras
   :members:

.. automodule:: finalg.infix_notation
   :members:

.. automodule:: finalg.examples
   :members:

.. automodule:: finalg.utilities
   :members:
   :undoc-members:

.. automodule:: finalg.my_math
   :members:
