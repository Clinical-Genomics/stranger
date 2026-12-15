import gzip
import logging
import shlex
import sys
from codecs import getreader, open
from pathlib import Path

try:
    from importlib.metadata import version
except ImportError:
    # Try backported to piPY<37 `importlib_resources`.
    from importlib_resources import version

import click
import coloredlogs

from stranger.constants import ANNOTATE_REPEAT_KEYS
from stranger.resources import repeats_json_path
from stranger.utils import (
    add_allele_counts_format,
    decompose_var,
    get_format_dicts,
    get_format_numbers,
    get_individual_index,
    get_info_dict,
    get_repeat_info,
    get_variant_line,
    parse_repeat_file,
    update_decomposed_variant_format_fields,
)

LOG = logging.getLogger(__name__)
LOG_LEVELS = ["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"]


def strip_dirs(arg: str) -> str:
    """Return a command line argument with any directories removed, keeping the file name,
    so that shared VCFs do not leak local paths. Handles both PATH and --option=PATH."""
    if arg.startswith("-") and "=" in arg:
        option, value = arg.split("=", 1)
        return f"{option}={strip_dirs(value)}"
    if "/" in arg:
        return Path(arg).name
    return arg


def get_run_headers() -> list:
    """Return VCF header lines with the stranger version and the command line it was run with,
    in the style of e.g. TRGT: ##strangerVersion=0.10.2 and ##strangerCommand=stranger --trgt in.vcf

    Directories are stripped from the program and file arguments, keeping only file names.
    """
    args = [strip_dirs(arg) for arg in sys.argv]
    return [
        f"##strangerVersion={version('stranger')}",
        f"##strangerCommand={shlex.join(args)}",
    ]


@click.command()
@click.argument("vcf")
@click.option(
    "-f",
    "--repeats-file",
    type=click.Path(
        exists=True,
        path_type=str,
    ),
    help="Path to a file with repeat definitions. See README for explanation",
    default=repeats_json_path,
    show_default=True,
)
@click.option("-i", "--family_id", default="1")
@click.option("-t", "--trgt", is_flag=True, help="File was produced with TRGT")
@click.option(
    "--loglevel",
    default="INFO",
    type=click.Choice(LOG_LEVELS),
    help="Set the level of log output.",
    show_default=True,
)
@click.version_option(version("stranger"))
@click.pass_context
def cli(context, vcf, family_id, repeats_file, loglevel, trgt):
    """Annotate str variants with str status"""
    coloredlogs.install(level=loglevel)
    LOG.info("Running stranger version %s", version("stranger"))

    repeat_information = None
    repeats_file_type = "tsv"
    if repeats_file.endswith(".json"):
        repeats_file_type = "json"
    LOG.info("Parsing repeats file %s", repeats_file)

    with open(repeats_file, "r") as file_handle:
        repeat_information = parse_repeat_file(file_handle, repeats_file_type)

    if not repeat_information:
        LOG.warning("Could not find any repeat info")
        context.abort()

    header_info_definitions = [
        {
            "id": "STR_STATUS",
            "num": "1",
            "type": "String",
            "desc": "Repeat expansion most severe status. Alternatives in [normal, pre_mutation, full_mutation]",
        },
        {
            "id": "STR_NORMAL_MAX",
            "num": "1",
            "type": "Integer",
            "desc": "Max number of repeats allowed to call as normal",
        },
        {
            "id": "STR_PATHOLOGIC_MIN",
            "num": "1",
            "type": "Integer",
            "desc": "Min number of repeats required to call as pathologic",
        },
        {
            "id": "SourceDisplay",
            "num": "1",
            "type": "String",
            "desc": "Source for variant definition, display",
        },
        {
            "id": "Source",
            "num": "1",
            "type": "String",
            "desc": "Source collection for variant definition",
        },
        {
            "id": "SourceId",
            "num": "1",
            "type": "String",
            "desc": "Source id for variant definition",
        },
        {
            "id": "SweGenMean",
            "num": "1",
            "type": "Float",
            "desc": "Average number of repeat unit copies in population",
        },
        {
            "id": "SweGenStd",
            "num": "1",
            "type": "Float",
            "desc": "Standard deviation of number of repeat unit copies in population",
        },
        {
            "id": "DisplayRU",
            "num": "1",
            "type": "String",
            "desc": "Display repeat unit familiar to clinician",
        },
        {
            "id": "InheritanceMode",
            "num": ".",
            "type": "String",
            "desc": "Main mode of inheritance for disorder",
        },
        {
            "id": "HGNCId",
            "num": "1",
            "type": "Integer",
            "desc": "HGNC gene id for associated disease gene",
        },
        {
            "id": "RankScore",
            "num": "1",
            "type": "String",
            "desc": "RankScore for variant in this family as family(str):score(int)",
        },
        {"id": "Disease", "num": "1", "type": "String", "desc": "Associated disorder"},
        {
            "id": "PathologicStruc",
            "num": ".",
            "type": "Integer",
            "desc": "Struc components counting towards pathogenicity as motif numbers",
        },
    ]

    stranger_headers = []
    for hdef in header_info_definitions:
        header = '##INFO=<ID={0},Number={1},Type={2},Description="{3}">'.format(
            hdef.get("id"), hdef.get("num"), hdef.get("type"), hdef.get("desc")
        )
        stranger_headers.append(header)
    stranger_headers.append(
        '##FORMAT=<ID=STR_PMC,Number=.,Type=Integer,Description="Repeat count per GT allele, '
        "in GT order, used for STR_STATUS. Only motifs in PathologicStruc are counted. "
        '. for a missing allele">'
    )
    format_numbers = {}

    if vcf.endswith(".gz"):
        LOG.info("Vcf is zipped")
        vcf_handle = getreader("utf-8")(gzip.open(vcf), errors="replace")
    else:
        vcf_handle = open(vcf, mode="r", encoding="utf-8", errors="replace")

    for line in vcf_handle:
        line = line.rstrip()
        if line.startswith("#"):
            if line.startswith("##"):
                get_format_numbers(line, format_numbers)
                click.echo(line)
                continue
            # Print the new header lines describing stranger annotation
            for header in get_run_headers():
                click.echo(header)
            for header in stranger_headers:
                click.echo(header)
            # Print the vcf header line
            header_info = line[1:].split("\t")
            click.echo(line)
            continue
        variant_info = dict(zip(header_info, line.split("\t")))
        variant_info["info_dict"] = get_info_dict(variant_info["INFO"])
        variant_info["alts"] = variant_info["ALT"].split(",")

        variant_infos = [variant_info]

        individual_index = None
        if "FORMAT" in header_info:
            individual_index = get_individual_index(header_info)
            variant_info["format_dicts"] = get_format_dicts(
                variant_info["FORMAT"],
                [variant_info[individual] for individual in header_info[individual_index:]],
            )

        if trgt and variant_info.get("format_dicts") and len(variant_info["alts"]) > 1:
            variant_infos = decompose_var(variant_info, format_numbers)

        for variant_info in variant_infos:
            repeat_data = get_repeat_info(variant_info, repeat_information)

            if repeat_data:
                variant_info["info_dict"]["STR_STATUS"] = repeat_data["most_severe_repeat_string"]
                variant_info["info_dict"]["STR_NORMAL_MAX"] = str(repeat_data["lower"])
                variant_info["info_dict"]["STR_PATHOLOGIC_MIN"] = str(repeat_data["upper"])
                variant_info["info_dict"]["RankScore"] = ":".join(
                    [str(family_id), str(repeat_data["rank_score"])]
                )

                for annotate_repeat_key in ANNOTATE_REPEAT_KEYS:
                    if repeat_data.get(annotate_repeat_key):
                        variant_info["info_dict"][annotate_repeat_key] = str(
                            repeat_data[annotate_repeat_key]
                        )

                if repeat_data.get("allele_counts") is not None:
                    add_allele_counts_format(variant_info, repeat_data["allele_counts"])

            if variant_info.get("format_dicts"):
                update_decomposed_variant_format_fields(variant_info, header_info, individual_index)

            click.echo(get_variant_line(variant_info, header_info))
