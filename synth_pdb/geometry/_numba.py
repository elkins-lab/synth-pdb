"""
Shared Numba JIT support for geometry operations.
"""

import os
from typing import Any


def _fallback_njit(func: Any = None, **kwargs: Any) -> Any:
    """No-op replacement for Numba's decorator when JIT is unavailable."""
    if func is None:
        return lambda decorated_func: decorated_func
    return func


njit: Any

try:
    if os.environ.get("NUMBA_DISABLE_JIT") == "1":
        raise ImportError("JIT disabled by environment variable")
    from numba import njit as _numba_njit
except ImportError:  # pragma: no cover
    # Fallback to no-op decorator if numba is not installed or disabled
    njit = _fallback_njit
else:
    njit = _numba_njit
