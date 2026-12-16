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
        assert "STR_PMC" in format_fields
        for sample_column in record[9:]:
            sample = dict(zip(format_fields, sample_column.split(":")))
            gts = sample["GT"].replace("|", "/").split("/")
            if all(allele == "." for allele in gts):
                assert sample["STR_PMC"] == "."
            else:
                counts = sample["STR_PMC"].split(",")
                assert len(counts) == len(gts)
                assert [count == "." for count in counts] == [allele == "." for allele in gts]


EXHU_FAMILY_VCF = """##fileformat=VCFv4.1
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference copy number">
##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit in the reference orientation">
##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat identifier">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Number of repeat units spanned by the allele">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\tfather
4\t100\t.\tC\t<STR12>\t.\tPASS\tEND=160;REF=20;RU=CAG;REPID=DOM\tGT:REPCN\t1/.:.\t./.:.\t0/0:20/20
4\t100\t.\tC\t<STR40>\t.\tPASS\tEND=160;REF=20;RU=CAG;REPID=DOM\tGT:REPCN\t./1:.\t./.:.\t./.:.
5\t100\t.\tC\t<STR80>\t.\tPASS\tEND=160;REF=8;RU=GAA;REPID=REC\tGT:REPCN\t0/1:8/80\t0/0:8/8\t./.:./.
"""

FAMILY_CATALOG = [
    {
        "LocusId": "DOM",
        "ReferenceRegion": "4:100-160",
        "NormalMax": 26,
        "PathologicMin": 36,
        "InheritanceMode": "AD",
    },
    {
        "LocusId": "REC",
        "ReferenceRegion": "5:100-160",
        "NormalMax": 33,
        "PathologicMin": 66,
        "InheritanceMode": "AR",
    },
]


def test_stranger_locus_status(tmp_path):
    """Test the locus status of a family, over the split rows of each locus"""
    # GIVEN a family where the child has a dominant 1/2 expansion split over two rows, the mother
    # has no call there, and the child carries a recessive expansion where the father has no call
    vcf_file = tmp_path / "family.vcf"
    vcf_file.write_text(EXHU_FAMILY_VCF)
    repeats_file = tmp_path / "catalog.json"
    repeats_file.write_text(json.dumps(FAMILY_CATALOG))

    # WHEN annotating it
    runner = CliRunner()
    result = runner.invoke(cli, ["-f", str(repeats_file), "-i", "fam", str(vcf_file)])
    assert result.exit_code == 0

    lines = result.output.splitlines()
    for header_id in ("STR_LOCUS_STATUS", "STR_LOCUS_REASON"):
        assert any(line.startswith(f"##INFO=<ID={header_id},") for line in lines)
    for header_id in ("STR_SAMPLE_STATUS", "STR_ALLELES_CALLED"):
        assert any(line.startswith(f"##FORMAT=<ID={header_id},") for line in lines)

    records = vcf_records(lines)
    assert len(records) == 3
    infos = [dict(entry.split("=", 1) for entry in record[7].split(";")) for record in records]
    samples = [
        [dict(zip(record[8].split(":"), column.split(":"))) for column in record[9:]]
        for record in records
    ]

    # THEN both rows of the dominant locus are a full mutation, also the row with the normal allele
    assert [info["STR_STATUS"] for info in infos[:2]] == ["normal", "full_mutation"]
    assert [info["STR_LOCUS_STATUS"] for info in infos[:2]] == ["full_mutation"] * 2
    assert [info["RankScore"] for info in infos[:2]] == ["fam:30"] * 2
    # AND the child has both alleles called over the two rows, and the mother none
    for row_samples in samples[:2]:
        assert [sample["STR_SAMPLE_STATUS"] for sample in row_samples] == [
            "full_mutation",
            "missing",
            "normal",
        ]
        assert [sample["STR_ALLELES_CALLED"] for sample in row_samples] == ["2", "0", "2"]

    # THEN the recessive locus is ranked from the missing father, above the child carrier
    assert infos[2]["STR_STATUS"] == "full_mutation"
    assert infos[2]["STR_LOCUS_STATUS"] == "missing"
    assert infos[2]["RankScore"] == "fam:15"
    assert [sample["STR_SAMPLE_STATUS"] for sample in samples[2]] == [
        "carrier",
        "normal",
        "missing",
    ]
