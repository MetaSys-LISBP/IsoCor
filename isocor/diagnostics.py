"""User-readable diagnostics and reproducibility information."""
import platform
import sys


def runtime_versions():
    """Report the active numerical environment without importing unused libraries."""
    try:
        from importlib.metadata import version
    except ImportError:  # Python 3.7
        try:
            from importlib_metadata import version
        except ImportError:
            version = None

    versions = {"python": platform.python_version()}
    for name in ("numpy", "scipy", "pandas"):
        module = sys.modules.get(name)
        if module is not None and hasattr(module, "__version__"):
            versions[name] = module.__version__
        elif version is not None:
            try:
                versions[name] = version(name)
            except (LookupError, ImportError):
                versions[name] = "not installed"
        else:
            versions[name] = "not loaded"
    return versions


def user_error(exc):
    """Preserve the original details while explaining common system failures."""
    if isinstance(exc, MemoryError):
        return ("Not enough memory to complete this calculation. Reduce the number "
                "of fragments or measured channels, or use a computer with more memory. "
                "No numerical result was returned for the failed calculation.")
    if isinstance(exc, PermissionError):
        return ("Cannot access the file or folder. Check permissions and close any "
                "application that may hold the file open. " + str(exc))
    if isinstance(exc, FileNotFoundError):
        return ("File or folder not found. Check the selected file paths and reload "
                "the missing file. " + str(exc))
    return str(exc) or ("Unexpected " + type(exc).__name__ +
                        ". Retry and report the input files and log if the error persists.")


def numeric_input(value, field, positive=False):
    """Report the field and value instead of a bare Python conversion error."""
    import math
    try:
        number = float(value)
        if not math.isfinite(number) or (positive and number <= 0):
            raise ValueError
        return number
    except (ValueError, TypeError, OverflowError):
        adjective = "positive finite" if positive else "finite"
        raise ValueError(f"{field}: enter a {adjective} number (received {value!r}).") from None
