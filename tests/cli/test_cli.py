import json
import sys
from importlib.metadata import version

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


def test_stranger_trgt_info_values(vcf_trgt_path, tmp_path):
    """Test that list and free text catalog annotations give valid INFO values and headers"""
    # GIVEN a catalog with a list PathologicStruc and InheritanceMode, and free text with
    # spaces and commas, for a locus in the TRGT VCF
    catalog = [
        {
            "LocusId": "DAB1",
            "TRID": "SCA37_DAB1",
            "NormalMax": 10,
            "PathologicMin": 31,
            "PathologicStruc": [0, 1],
            "InheritanceMode": ["AD", "AR"],
            "Disease": "Spinocerebellar ataxia, type 37",
            "SourceDisplay": "Seixas et al 2017, Am J Hum Genet",
            "HGNCId": 2661,
        }
    ]
    repeats_file = tmp_path / "catalog.json"
    repeats_file.write_text(json.dumps(catalog))

    # WHEN annotating the TRGT VCF
    runner = CliRunner()
    result = runner.invoke(cli, ["--trgt", "-f", str(repeats_file), vcf_trgt_path])
    assert result.exit_code == 0

    # THEN the list annotations are declared as lists
    lines = result.output.splitlines()
    headers = [line for line in lines if line.startswith("##INFO")]
    assert (
        '##INFO=<ID=PathologicStruc,Number=.,Type=Integer,Description="Struc components counting'
        ' towards pathogenicity as motif numbers">' in headers
    )
    assert any(header.startswith("##INFO=<ID=InheritanceMode,Number=.,") for header in headers)

    # AND the annotated variants have comma separated lists and percent-encoded free text
    infos = [line.split("\t")[7] for line in lines if "TRID=SCA37_DAB1" in line]
    assert infos
    for info in infos:
        annotations = dict(entry.split("=", 1) for entry in info.split(";") if "=" in entry)
        assert annotations["PathologicStruc"] == "0,1"
        assert annotations["InheritanceMode"] == "AD,AR"
        assert annotations["Disease"] == "Spinocerebellar%20ataxia%2C%20type%2037"
        assert annotations["SourceDisplay"] == "Seixas%20et%20al%202017%2C%20Am%20J%20Hum%20Genet"
        assert annotations["HGNCId"] == "2661"
        # AND there is no whitespace in the INFO field
        assert " " not in info
        # AND every INFO key is declared in the header
        header_ids = {header.split("ID=", 1)[1].split(",", 1)[0] for header in headers}
        assert set(entry.split("=", 1)[0] for entry in info.split(";")) <= header_ids


def test_stranger_trgt_allele_counts(vcf_trgt_path):
    """Test that split TRGT records keep per allele values in GT order, and get STR_PMC"""
    # GIVEN a TRGT VCF with a 1/2 call at multi-ALT records

    # WHEN annotating it
    runner = CliRunner()
    result = runner.invoke(cli, ["--trgt", vcf_trgt_path])
    assert result.exit_code == 0

    # THEN the repeat count FORMAT field is declared
    lines = result.output.splitlines()
    assert any(line.startswith("##FORMAT=<ID=STR_PMC,Number=.,Type=Integer,") for line in lines)

    # AND each split row has one value per GT allele, missing for the other ALT
    records = vcf_records(lines)
    assert records
    for record in records:
        sample = dict(zip(record[8].split(":"), record[9].split(":")))
        assert sample["GT"] in ("1/.", "./1")
        for field in ("MC", "AL", "STR_PMC"):
            values = sample[field].split(",")
            assert len(values) == 2
            missing_index = 1 if sample["GT"] == "1/." else 0
            assert values[missing_index] == "."
            assert values[1 - missing_index] != "."


def test_stranger_exhu_allele_counts(vcf_path):
    """Test that ExpansionHunter calls get repeat counts per GT allele, with missing kept"""
    # GIVEN an ExpansionHunter VCF

    # WHEN annotating it
    runner = CliRunner()
    result = runner.invoke(cli, [vcf_path])
    assert result.exit_code == 0

    # THEN every annotated sample has a STR_PMC value matching its GT alleles
    records = vcf_records(result.output.splitlines())
    assert records
    for record in records:
        if "STR_STATUS" not in record[7]:
            continue
        format_fields = record[8].split(":")
        assert format_fields[-1] == "STR_PMC"
        for sample_column in record[9:]:
            sample = dict(zip(format_fields, sample_column.split(":")))
            gts = sample["GT"].replace("|", "/").split("/")
            if all(allele == "." for allele in gts):
                assert sample["STR_PMC"] == "."
            else:
                counts = sample["STR_PMC"].split(",")
                assert len(counts) == len(gts)
                assert [count == "." for count in counts] == [allele == "." for allele in gts]
