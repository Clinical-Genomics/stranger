import sys
from importlib.metadata import version

from click.testing import CliRunner

from stranger.cli import cli


def test_stranger_cli_version():
    runner = CliRunner()
    result = runner.invoke(cli, ["--version"])
    assert result.exit_code == 0


def test_stranger_cli(vcf_path):
    runner = CliRunner()
    result = runner.invoke(cli, [vcf_path])
    assert result.exit_code == 0


def test_stranger_cli_zipped(vcf_zipped_path):
    runner = CliRunner()
    result = runner.invoke(cli, [vcf_zipped_path])
    assert result.exit_code == 0


def test_stranger_trgt(vcf_trgt_path):
    runner = CliRunner()
    result = runner.invoke(cli, ["--trgt", vcf_trgt_path])
    assert result.exit_code == 0


def test_stranger_trgt_dot_mc(vcf_trgt_path_dot_mc):
    runner = CliRunner()
    result = runner.invoke(cli, ["--trgt", vcf_trgt_path_dot_mc])
    assert result.exit_code == 0


def test_stranger_run_headers(vcf_path, monkeypatch):
    """Test that the output VCF header records the stranger version and command line"""
    # GIVEN stranger run from an install directory, with paths and a file name containing a space
    argv = [
        "/home/user/venv/bin/stranger",
        "--repeats-file=/data/catalogs/variant_catalog.json",
        "--loglevel",
        "ERROR",
        "/data/cases/my case.vcf",
    ]
    monkeypatch.setattr(sys, "argv", argv)

    # WHEN annotating a VCF
    runner = CliRunner()
    result = runner.invoke(cli, [vcf_path])
    assert result.exit_code == 0

    # THEN the version and the quoted command line, without directories, are in the header
    lines = [line for line in result.output.splitlines() if line.startswith("#")]
    assert f"##strangerVersion={version('stranger')}" in lines
    assert (
        "##strangerCommand=stranger --repeats-file=variant_catalog.json --loglevel ERROR "
        "'my case.vcf'"
    ) in lines
    # AND they come before the column header line, after the input meta lines
    column_header = next(i for i, line in enumerate(lines) if line.startswith("#CHROM"))
    assert lines.index(f"##strangerVersion={version('stranger')}") < column_header
    assert lines[0].startswith("##fileformat=")
