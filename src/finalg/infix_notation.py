
class InfixNotation:
    """Creates a context manager for doing finite algebra calculations using infix notation.

    The values of the element map support infix operators. A group's single operation is
    written with ``+``.

    Example::

        s3 = generate_symmetric_group(3)
        with InfixNotation(s3) as f:
            print(f['(0)(1 2)'] + f['(0 1 2)'])

    which prints ``(0 2)``.

    """

    def __init__(self, algebra):
        self.element_map = algebra.element_map()

    def __enter__(self):
        return self.element_map

    def __exit__(self, _type, value, traceback):
        pass


