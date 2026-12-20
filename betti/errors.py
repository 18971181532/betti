"""The errors betti raises on purpose.

InputError     the caller handed us a simplex list, a filtration or a
               certificate that betti cannot use, or a bad command line
               (exit code 3).
InternalError  an invariant inside betti broke (exit code 2).

A false claim found by the checker is not an exception: the oracle returns a
list of problems and the command line exits with code 1.
"""


class BettiError(Exception):
    """Base class for every error raised on purpose."""


class InputError(BettiError):
    def __init__(self, message, where=None):
        self.message = message
        self.where = where
        super().__init__(f"{where}: {message}" if where else message)


class InternalError(BettiError):
    pass
