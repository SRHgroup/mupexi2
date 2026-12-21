"""How run_vep reports a failed VEP run.

Three things used to go wrong at once when VEP produced nothing. communicate() returned bytes because
Popen was not in text mode, so testing a str literal against it raised TypeError; that made the
GRCh38/liftover hint unreachable and buried the real VEP message under a traceback pointing at the error
handler. And the handler ended in a bare sys.exit(), which exits 0 -- so the TypeError was the only reason
a failed run was visible to SLURM at all, and fixing only the bytes comparison would have turned every VEP
failure into a silent success.
"""
import subprocess
from types import SimpleNamespace

import pytest

from mupexi2.core import run_vep

LIBNSL = "perl: error while loading shared libraries: libnsl.so.1: cannot open shared object file"
ASSEMBLY_ERROR = "Can't use an undefined value as a symbol reference at /path/vep line 1"


class FakeVEP:
    """Stands in for the VEP process: writes what it is told to its -o path, then reports a status."""

    def __init__(self, stderr="", returncode=0, writes=""):
        self.stderr, self.returncode, self.writes = stderr, returncode, writes

    def __call__(self, popen_args, **kwargs):
        assert kwargs.get("text") is True, "stderr must be decoded, or the str comparisons below raise"
        out_path = popen_args[popen_args.index("-o") + 1]
        with open(out_path, "w") as handle:
            handle.write(self.writes)
        self.returncode_seen = True
        return SimpleNamespace(communicate=lambda: ("", self.stderr), returncode=self.returncode)


def _run(monkeypatch, tmp_path, fake):
    monkeypatch.setattr(subprocess, "Popen", fake)
    return run_vep(vcf_sorted_file=SimpleNamespace(name=str(tmp_path / "in.vcf")), webserver=None,
                   tmp_dir=str(tmp_path), vep_path="/bin/vep", vep_dir=str(tmp_path), keep_tmp=None,
                   file_prefix="x", outdir=str(tmp_path), input_assembly=None, fork=1,
                   species=SimpleNamespace(assembly="GRCh38", species="homo_sapiens"))


def test_empty_output_exits_non_zero(monkeypatch, tmp_path):
    # The whole point: a dead VEP run must not look like success to the scheduler.
    with pytest.raises(SystemExit) as excinfo:
        _run(monkeypatch, tmp_path, FakeVEP(stderr=LIBNSL, returncode=127))
    assert excinfo.value.code != 0
    assert excinfo.value.code is not None, "a bare sys.exit() would exit 0"


def test_the_real_vep_message_is_readable(monkeypatch, tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        _run(monkeypatch, tmp_path, FakeVEP(stderr=LIBNSL, returncode=127))
    message = str(excinfo.value.code)
    assert LIBNSL in message
    assert "b'" not in message, "bytes repr instead of text"


def test_the_assembly_hint_is_reachable(monkeypatch, tmp_path):
    # This hint existed for the most common user error and had never once been printed.
    with pytest.raises(SystemExit) as excinfo:
        _run(monkeypatch, tmp_path, FakeVEP(stderr=ASSEMBLY_ERROR, returncode=1))
    assert "liftover option" in str(excinfo.value.code)


def test_the_hint_is_not_shown_for_unrelated_failures(monkeypatch, tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        _run(monkeypatch, tmp_path, FakeVEP(stderr=LIBNSL, returncode=127))
    assert "liftover option" not in str(excinfo.value.code)


def test_nonzero_status_fails_even_with_output(monkeypatch, tmp_path):
    # An empty-file test alone misses a VEP that died after writing a header.
    with pytest.raises(SystemExit) as excinfo:
        _run(monkeypatch, tmp_path, FakeVEP(stderr="killed", returncode=137, writes="## header\n"))
    assert "137" in str(excinfo.value.code)


def test_a_good_run_returns_the_file(monkeypatch, tmp_path):
    vep_file = _run(monkeypatch, tmp_path, FakeVEP(returncode=0, writes="## VEP\n#Uploaded_variation\n"))
    with open(vep_file.name) as handle:
        assert handle.read().startswith("## VEP")
