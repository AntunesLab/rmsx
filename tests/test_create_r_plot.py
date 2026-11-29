from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from rmsx import core as rmsx_core


def _fake_rscript(returncode: int, png: Path | None = None):
    """Stand in for Rscript the way subprocess.run really behaves: stdout and
    stderr are None unless the caller asked for them to be captured."""

    def run(cmd, capture_output=False, **kwargs):
        if png is not None and "--version" not in cmd:
            png.write_bytes(b"")
        captured = "" if capture_output else None
        return subprocess.CompletedProcess(cmd, returncode, stdout=captured, stderr=captured)

    return run


@pytest.fixture
def plot_inputs(tmp_path: Path) -> tuple[str, str, str]:
    paths = [tmp_path / "rmsx_test_1.000_ns.csv", tmp_path / "rmsd.csv", tmp_path / "rmsf.csv"]
    for path in paths:
        path.write_text("")
    return str(paths[0]), str(paths[1]), str(paths[2])


@pytest.mark.parametrize("verbose", [True, False])
def test_create_r_plot_reports_success(monkeypatch, capsys, tmp_path, plot_inputs, verbose) -> None:
    monkeypatch.setattr(rmsx_core.subprocess, "run", _fake_rscript(0, png=tmp_path / "plot.png"))
    monkeypatch.setattr(rmsx_core, "Image", None)

    assert rmsx_core.create_r_plot(*plot_inputs, verbose=verbose) is True

    output = capsys.readouterr().out
    assert "An unexpected error occurred" not in output
    if verbose:
        assert "R script executed successfully." in output


def test_create_r_plot_reports_verbose_failure(monkeypatch, capsys, plot_inputs) -> None:
    monkeypatch.setattr(rmsx_core.subprocess, "run", _fake_rscript(1))

    assert rmsx_core.create_r_plot(*plot_inputs, verbose=True) is False

    output = capsys.readouterr().out
    assert "R script execution failed." in output
    assert "An unexpected error occurred" not in output
