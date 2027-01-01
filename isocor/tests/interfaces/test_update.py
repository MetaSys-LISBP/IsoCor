"""Notify users only when a strictly newer release is available."""
import io
import pytest
from isocor.ui import isocorgui

@pytest.mark.parametrize("version,notify", [("2.2.4", False), ("3.0.0", False), ("3.0.1", True)])
def test_update_check(monkeypatch, version, notify):
    calls = []
    monkeypatch.setattr(isocorgui.urllib.request, "urlopen",
                        lambda *a, **k: io.BytesIO(("__version__ = '%s'" % version).encode()))
    monkeypatch.setattr(isocorgui.messagebox, "showwarning", lambda *a: calls.append(a))
    isocorgui.checkupdateto()
    assert bool(calls) == notify
