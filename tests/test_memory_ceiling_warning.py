"""An assembler's memory ceiling is a promise the host has to keep, and the run says when it cannot.

MEGAHIT and metaSPAdes size their own pools from `-m`. Where the host cannot satisfy it the process
dies minutes in having used almost none of it, which reads as a workload failure and is a
provisioning one: one benchmark lost thirteen hours to fourteen concurrent assemblies each asking
for 300 GB on a machine with far less, every one failing about twenty minutes in under 21 GB of peak RSS.
"""

from metawrap2 import limits as _limits
from metawrap2.modules import assembly


def _capture(monkeypatch):
    said = []
    monkeypatch.setattr(assembly, "warning", lambda message: said.append(message))
    return said


def test_a_ceiling_that_fits_what_is_free_says_nothing(monkeypatch):
    said = _capture(monkeypatch)
    monkeypatch.setattr(_limits, "available_memory_bytes", lambda: 200 * 1024**3)
    assembly.warn_if_memory_unavailable(90)
    assert said == []


def test_a_ceiling_above_what_is_free_names_both_numbers(monkeypatch):
    said = _capture(monkeypatch)
    monkeypatch.setattr(_limits, "available_memory_bytes", lambda: 120 * 1024**3)
    assembly.warn_if_memory_unavailable(300)
    assert len(said) == 1
    assert "300 GB" in said[0] and "120 GB" in said[0]
    assert "reserve" in said[0]


def test_an_unreadable_machine_is_not_guessed_at(monkeypatch):
    said = _capture(monkeypatch)
    monkeypatch.setattr(_limits, "available_memory_bytes", lambda: None)
    assembly.warn_if_memory_unavailable(300)
    assert said == []


def test_available_memory_reads_memavailable(monkeypatch, tmp_path):
    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemTotal:       1543234000 kB\nMemAvailable:    123456789 kB\n")
    real_open = open

    def fake_open(path, *args, **kwargs):
        return real_open(meminfo if path == "/proc/meminfo" else path, *args, **kwargs)

    monkeypatch.setattr("builtins.open", fake_open)
    assert _limits.available_memory_bytes() == 123456789 * 1024


def test_available_memory_is_none_without_the_file(monkeypatch):
    def fake_open(path, *args, **kwargs):
        raise OSError("no /proc here")

    monkeypatch.setattr("builtins.open", fake_open)
    assert _limits.available_memory_bytes() is None
