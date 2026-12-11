from math import log1p
import os
from pathlib import Path
import shutil
import subprocess
from unittest.mock import Mock

import pytest


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "rmsx" / "test_files"


def test_cli_passes_plot_units_to_analysis(monkeypatch):
    from rmsx import cli

    analysis = Mock()
    monkeypatch.setattr(cli, "run_rmsx", analysis)
    cli.main(["top.pdb", "traj.xtc", "--plot-time-unit", "ps", "--plot-distance-unit", "nm"])
    analysis.assert_called_once_with("top.pdb", "traj.xtc", plot_time_unit="ps", plot_distance_unit="nm")


@pytest.mark.parametrize("runner, option", [
    ("run_rmsx", {"plot_time_unit": "minutes"}),
    ("run_rmsx_flipbook", {"plot_distance_unit": "kilometers"}),
])
def test_invalid_plot_units_fail_before_output_creation(tmp_path, runner, option):
    from rmsx import core

    out = tmp_path / "results"
    with pytest.raises(ValueError):
        getattr(core, runner)(
            str(DATA / "1UBQ.pdb"), str(DATA / "mon_sys.dcd"), output_dir=str(out),
            num_slices=2, end_frame=9, verbose=False, **option,
        )
    assert not out.exists()


def test_masked_flipbook_forwards_plot_units_and_preserves_analysis(tmp_path, monkeypatch):
    pytest.importorskip("MDAnalysis")
    from rmsx import core

    commands = []

    def record_plot(argv, **kwargs):
        if argv[1] != "--version":
            commands.append(argv)
        return subprocess.CompletedProcess(argv, 0, "", "")

    monkeypatch.setattr(core.subprocess, "run", record_plot)
    monkeypatch.setattr(core, "run_flipbook", lambda directory, **kwargs: Path(directory))
    settings = dict(
        topology_file=str(DATA / "1UBQ.pdb"),
        trajectory_file=str(DATA / "mon_sys.dcd"),
        num_slices=2,
        start_frame=4,
        end_frame=13,
        mask="segid 7 and resid 1:2",
        sync_color_scale=True,
        manual_length_ns=0.25,
        summary_n=None,
        verbose=False,
    )
    standard = core.run_rmsx_flipbook(output_dir=str(tmp_path / "standard"), **settings)
    converted = core.run_rmsx_flipbook(
        output_dir=str(tmp_path / "converted"), plot_time_unit="PS", plot_distance_unit="NM", **settings
    )

    assert len(commands) == 2
    assert commands[-1][13:15] == ["ps", "nm"]
    assert float(commands[-1][15]) == 0.25
    tables_and_pdbs = [*standard.glob("*.csv"), *standard.glob("slice_*_first_frame.pdb")]
    assert len(tables_and_pdbs) == 6  # RMSX, RMSD, RMSF, mask, and two Flipbook slices
    for path in tables_and_pdbs:
        assert path.read_bytes() == (converted / path.name).read_bytes()


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript is unavailable")
def test_r_panels_convert_values_times_log_scale_and_limits(tmp_path):
    csv = tmp_path / "rmsx_demo_2.000_ns.csv"
    csv.write_text(
        "ResidueID,ChainID,slice_1_log.dcd,slice_2_log.dcd\n"
        f"5,A,{log1p(10)},{log1p(20)}\n"
    )
    rmsd = tmp_path / "rmsd.csv"
    rmsd.write_text("Frame,Time,RMSD\n17,5000,0\n18,5750,10\n19,7000,20\n")
    rmsf = tmp_path / "rmsf.csv"
    rmsf.write_text("ResidueID,RMSF\n5,30\n")

    # Inspect the ggplot objects at assembly time. This also exercises the real R argument parser.
    check = r"""
        deps <- c("ggplot2", "viridis", "dplyr", "tidyr", "stringr", "readr", "gridExtra")
        if (!all(vapply(deps, requireNamespace, logical(1), quietly = TRUE))) quit(status = 77)
        source(Sys.getenv("RMSX_PLOT_SCRIPT"))
        plot_triple <- function(heatmap, rmsd, rmsf) {
            near <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y)))
            times <- plot_times("", data.frame(Time = c(5000, 5750, 7000)), "ps", 1)
            stopifnot(near(times$duration, 1000), near(times$time_points, c(0, 375, 1000)))
            for (duration in c(2, 2000)) {  # the same single window in ns and ps
                one_slice <- data.frame(Time_Point = duration / 2, Residue = 5, RMSF = 1)
                p <- plot_rmsx(one_slice, FALSE, "viridis", duration, duration, NA, NA)
                tile <- ggplot_build(p)$data[[1]]
                stopifnot(near(tile$xmin, 0), near(tile$xmax, duration))
            }
            rmsd_layer <- ggplot_build(rmsd)$data[[1]]
            rmsf_layer <- ggplot_build(rmsf)$data[[1]]
            stopifnot(
                near(heatmap$data$Time_Point, c(0.5, 1.5)),
                near(heatmap$data$RMSF, log1p(c(1, 2))),
                near(heatmap$scales$get_scales("fill")$limits, log1p(c(1, 2))),
                near(rmsd_layer$x, c(0, 0.75, 2)),
                near(rmsd_layer$y, c(0, 1, 2)),
                near(rmsf_layer$x, 5), near(rmsf_layer$y, 3),
                grepl("ns", heatmap$labels$x), grepl("nm", heatmap$labels$fill),
                grepl("nm", rmsd$labels$y), grepl("nm", rmsf$labels$y)
            )
            checked <<- TRUE
        }
        checked <- FALSE
        save_plot <- function(...) NULL
        main()
        stopifnot(checked)
    """
    result = subprocess.run(
        ["Rscript", "--vanilla", "-e", check, str(csv), str(rmsd), str(rmsf),
         "FALSE", "TRUE", "viridis", str(log1p(10)), str(log1p(20)), "TRUE", "",
         "FALSE", "ns", "nm", ""],
        env={**os.environ, "RMSX_PLOT_SCRIPT": str(ROOT / "rmsx/r_scripts/plot_rmsx.R")},
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    if result.returncode == 77:
        pytest.skip("R plotting packages are unavailable")
    assert result.returncode == 0, result.stdout + result.stderr
