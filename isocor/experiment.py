"""Compatibility import for the generalized metabolite corrector.

The implementation is in generalized_corrector. Both module paths refer
to the same module, so existing imports and monkeypatches continue to work.
"""
import sys
from . import generalized_corrector as _implementation
sys.modules[__name__] = _implementation
