import json

import pytest
from click.testing import CliRunner

from stranger.cli import cli


def vcf_records(lines: list) -> list:
    """Return the VCF records in CLI output lines, split into columns, skipping log lines"""
    return [
        line.split("\t")
        for line in lines
        if not line.startswith("#") and len(line.split("\t")) >= 10
    ]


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


@pytest.mark.parametrize(
    "catalog",
    [
        # no NormalMax and PathologicMin
        [{"LocusId": "HTT", "ReferenceRegion": "4:3076603-3076660"}],
        # invalid limits
        [
            {
                "LocusId": "HTT",
                "NormalMax": "-",
                "PathologicMin": "-",
                "Disease": "-",
                "ReferenceRegion": "4:3076603-3076660",
            }
        ],
    ],
)
def test_stranger_catalog_without_limits(vcf_path, tmp_path, catalog):
    """Test that a catalog without repeat limits gives a warning and unannotated records"""
    # GIVEN a catalog where no locus has valid NormalMax and PathologicMin
    repeats_file = tmp_path / "catalog.json"
    repeats_file.write_text(json.dumps(catalog))

    # WHEN annotating a VCF with it
    runner = CliRunner()
    result = runner.invoke(cli, ["-f", str(repeats_file), vcf_path])

    # THEN stranger does not fail
    assert result.exit_code == 0

    # AND the records are written without annotation
    with open(vcf_path) as vcf_handle:
        input_records = [line.rstrip("\n") for line in vcf_handle if not line.startswith("#")]
    output_records = ["\t".join(record) for record in vcf_records(result.output.splitlines())]
    assert output_records == input_records
