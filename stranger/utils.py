import copy
import logging
import re
from typing import Iterable
from urllib.parse import quote

import yaml

from stranger.constants import (
    ANNOTATE_REPEAT_KEYS,
    LOCUS_RANK_SCORE,
    RANK_SCORE,
    RECESSIVE_INHERITANCE_MODES,
)

NUM = re.compile(r"\d+")

LOG = logging.getLogger(__name__)


def encode_info_value(value) -> str:
    """Return a single INFO value as a percent-encoded string.

    Encodes the characters VCF 4.3 reserves in INFO values (``%,;=:``, whitespace) along with
    everything else outside letters, digits and ``_.-~/``. Non-ASCII text is encoded as UTF-8
    bytes, so values stay ASCII as VCF 4.1/4.2 require. Decode with ``urllib.parse.unquote``.
    E.g. "GeneReviews Internet 2019-11-07" becomes "GeneReviews%20Internet%202019-11-07".
    """
    return quote(str(value))


def format_info_value(value) -> str:
    """Format a repeat catalog value for a VCF INFO field.

    Lists, e.g. a PathologicStruc of [0, 1, 2, 6], are written as comma-separated values,
    "0,1,2,6", matching a Number=. header. Each value is percent-encoded.
    """
    if isinstance(value, (list, tuple)):
        return ",".join(encode_info_value(item) for item in value)
    return encode_info_value(value)


def parse_tsv(file_handle: Iterable) -> dict:
    """Parse a repeats file in the tsv file format, returning a repeat_info dict."""
    repeat_info = {}
    header = []
    for i, line in enumerate(file_handle, 1):
        if not len(line) > 1:
            continue
        line = line.rstrip()
        if line.startswith("#"):
            if not line.startswith("##"):
                header = line[1:].split("\t")
            continue
        line = line.split("\t")
        if not len(line) == len(header):
            LOG.warning("\t".join(line))
            raise SyntaxError("Line {0} is malformed".format(i))
        repeat = dict(zip(header, line))
        try:
            repeat["hgnc_id"] = int(repeat["hgnc_id"])
            repeat["normal_max"] = int(repeat["normal_max"])
            repeat["pathologic_min"] = int(repeat["pathologic_min"])
        except ValueError as err:
            LOG.warning("Line %s is malformed", i)
            LOG.warning("\t".join(line))
            raise err
        repeat_info[repeat["repid"]] = repeat

    return repeat_info


def parse_json(file_handle: Iterable[str]) -> dict:
    """Parse a repeats file in the .json format, returning a repeat_info dict."""
    repeat_info = {}
    try:
        raw_info = yaml.safe_load(file_handle)
    except yaml.YAMLError as err:
        raise SyntaxError("Repeats file is malformed")
    for i, repeat_unit in enumerate(raw_info, 1):
        try:
            repid = repeat_unit["LocusId"]
        except KeyError as err:
            raise SyntaxError("Repeat number {0} is missing 'LocusId'".format(i))
        try:
            normal_max = repeat_unit["NormalMax"]
        except KeyError as err:
            LOG.warning(
                "Repeat number {0} ({1}) is missing 'NormalMax'. Skipping..".format(i, repid)
            )
            continue
        try:
            pathologic_min = repeat_unit["PathologicMin"]
        except KeyError as err:
            LOG.warning(
                "Repeat number {0} ({1}) is missing 'PathologicMin'. Skipping..".format(i, repid)
            )
            continue

        # ExHu 3.0 release candidate repids include the pathologic region of interest, but not the final version
        repeat_info[repid] = dict(normal_max=normal_max, pathologic_min=pathologic_min)

        for annotated_key in ANNOTATE_REPEAT_KEYS:
            if annotated_key in repeat_unit:
                repeat_info[repid][annotated_key] = repeat_unit.get(annotated_key)

        if "PathologicStruc" in repeat_unit:
            repeat_info[repid]["pathologic_struc"] = repeat_unit["PathologicStruc"]

        if "TRID" in repeat_unit:
            # TRGT uses TRID instead of REPID
            trid = repeat_unit["TRID"]

            repeat_info[trid] = dict(normal_max=normal_max, pathologic_min=pathologic_min)

            for annotated_key in ANNOTATE_REPEAT_KEYS:
                if annotated_key in repeat_unit:
                    repeat_info[trid][annotated_key] = repeat_unit.get(annotated_key)

            if "PathologicStruc" in repeat_unit:
                repeat_info[trid]["pathologic_struc"] = repeat_unit["PathologicStruc"]

        # From ExHu 3.0 repids include the region of interest.
        try:
            reference_region = repeat_unit["ReferenceRegion"]
        except KeyError as err:
            LOG.warning(
                "Repeat number {0} ({1}) is missing 'ReferenceRegion'. Skipping..".format(i, repid)
            )
            continue

        if "PathologicRegion" in repeat_unit:
            repid += "_" + repeat_unit["PathologicRegion"]
        else:
            try:
                repid += "_" + reference_region
            except TypeError as err:
                LOG.warning(
                    "Repeat number {0} ({1}) has multiple 'ReferenceRegion' but no 'PathologicRegion'. Skipping..".format(
                        i, repid
                    )
                )
                continue

        # ExHu 3.0 release candidate repids include the pathologic region of interest, but not the final version
        repeat_info[repid] = dict(normal_max=normal_max, pathologic_min=pathologic_min)

        for annotated_key in ANNOTATE_REPEAT_KEYS:
            if repeat_unit.get(annotated_key):
                repeat_info[repid][annotated_key] = repeat_unit.get(annotated_key)

        if "PathologicStruc" in repeat_unit:
            repeat_info[repid]["pathologic_struc"] = repeat_unit["PathologicStruc"]

    return repeat_info


def parse_repeat_file(file_handle: Iterable[str], repeats_file_type: str = "tsv") -> dict:
    """Parse a file with information about the repeats"""
    repeat_info = {}
    if repeats_file_type == "tsv":
        repeat_info = parse_tsv(file_handle)
    elif repeats_file_type == "json":
        repeat_info = parse_json(file_handle)

    return repeat_info


def get_exhu_repeat_res_from_alts(variant_info: dict) -> list:
    """Get ExHu repeat results from alts field of variant info"""
    alleles = variant_info["alts"]
    repeat_res = []
    for allele in alleles:
        if allele == ".":
            repeat_res.extend([0])
        else:
            repeat_res.extend([int(num) for num in NUM.findall(allele)])
        if not repeat_res:
            LOG.warning("Allele information is not on correct format: %s", allele)
            raise SyntaxError("Allele on wrong format")
    return repeat_res


def get_repeat_id(variant_info: dict, repeat_info: dict) -> str:
    """
    First tries to get variant id from REPID,
    if that is not successful, try to get variant id from TRID (TRGT).
    If there is an exact match between TRID in repeat config info and variant, use it.
    Else, if the ID is formatted with underscore (STRchive),
    grab the part which is after the underscore, or otherwise take the whole ID (PacBio).
    """
    info_dict = variant_info.get("info_dict", {})

    repid = info_dict.get("REPID")
    trid = info_dict.get("TRID")

    if repid:
        return repid

    if not trid:
        return None

    if trid in repeat_info:
        return trid

    if "_" in trid:
        return trid.split("_", 1)[1]

    return trid


def get_repeat_info(variant_info: dict, repeat_info: dict) -> dict:
    """Find the correct mutation level of a str variant

    Args:
        variant_info(dict): A variant info dict (from VCF)
        repeat_info(dict): A repeat info dict (from config catalog)

    Returns:
        (dict): With repeat level, lower and upper limits
    """

    # There can be one or more alternatives (each ind can have at most two of those)
    repeat_id = get_repeat_id(variant_info, repeat_info)

    if not repeat_id in repeat_info:
        LOG.warning("No info for repeat id %s", repeat_id)
        return None

    rep_lower = repeat_info[repeat_id].get("normal_max", -1)
    rep_upper = repeat_info[repeat_id].get("pathologic_min", -1)
    rank_score = 0

    repeat_string = ""
    repeat_strings = []

    allele_counts = get_allele_counts(variant_info, repeat_info)
    if allele_counts is not None:
        repeat_res = [
            count for sample_counts in allele_counts for count in sample_counts if count is not None
        ]
        if not repeat_res:
            # No sample has a called allele on this row. The row status stays normal, and the
            # missing call is reported by the locus status, see annotate_locus.
            repeat_res = [0]
    elif variant_info.get("format_dicts"):
        repeat_res = get_trgt_repeat_res(variant_info, repeat_info)
    else:
        repeat_res = get_exhu_repeat_res_from_alts(variant_info)

    for repeat_number in repeat_res:
        if repeat_number <= rep_lower:
            repeat_strings.append("normal")
            if rank_score < RANK_SCORE["normal"]:
                rank_score = RANK_SCORE["normal"]
                repeat_string = "normal"
        elif repeat_number < rep_upper:
            repeat_strings.append("pre_mutation")
            if rank_score < RANK_SCORE["pre_mutation"]:
                rank_score = RANK_SCORE["pre_mutation"]
                repeat_string = "pre_mutation"
        else:
            repeat_strings.append("full_mutation")
            rank_score = RANK_SCORE["full_mutation"]
            repeat_string = "full_mutation"

    repeat_data = dict(
        most_severe_repeat_string=repeat_string,
        repeat_strings=repeat_strings,
        lower=rep_lower,
        upper=rep_upper,
        rank_score=rank_score,
        allele_counts=allele_counts,
        recessive=is_recessive(repeat_info[repeat_id].get("InheritanceMode")),
    )

    for annotate_repeat_key in ANNOTATE_REPEAT_KEYS:
        if repeat_info[repeat_id].get(annotate_repeat_key):
            repeat_data[annotate_repeat_key] = format_info_value(
                repeat_info[repeat_id][annotate_repeat_key]
            )

    return repeat_data


def split_gt(gt: str) -> tuple:
    """Split a GT string into its allele strings and separator, e.g. "0|1" into (["0", "1"], "|")."""
    sep = "|" if "|" in gt else "/"
    return gt.split(sep), sep


def get_pathologic_count(motif_counts: str, pathologic_struc: list | None = None) -> int:
    """Return the pathologic repeat count of one TRGT allele MC value.

    An MC value has one count per motif, separated by underscore, e.g. "27_9". Only motifs
    listed in PathologicStruc count, or all motifs when the catalog has no PathologicStruc.
    """
    counts = motif_counts.split("_")
    if len(counts) == 1:
        return int(counts[0])
    if pathologic_struc is None:
        pathologic_struc = range(len(counts))
    return sum(int(count) for index, count in enumerate(counts) if index in pathologic_struc)


def _is_int(value: str) -> bool:
    return value.lstrip("-").isdigit()


def get_trgt_allele_counts(format_dict: dict, pathologic_struc: list | None = None) -> list:
    """Return the pathologic repeat count of each GT allele of a TRGT sample, None if missing.

    TRGT writes MC with one value per GT allele, in GT order, e.g. GT "0/1" with MC "19,25".
    A missing GT allele, or a missing MC value, gives None rather than a count of 0.
    """
    mc = format_dict.get("MC") or "."
    values = mc.split(",")
    gt = format_dict.get("GT")
    gts = split_gt(gt)[0] if gt else None

    if gts is None or len(values) != len(gts):
        # No GT, or a single MC value per sample as written by older stranger versions when splitting
        # multi-ALT records. Count the values without assigning them to GT alleles.
        if gts is not None and all(allele == "." for allele in gts):
            return [None] * len(gts)
        return [
            None if value == "." else get_pathologic_count(value, pathologic_struc)
            for value in values
        ]

    return [
        None if allele == "." or value == "." else get_pathologic_count(value, pathologic_struc)
        for allele, value in zip(gts, values)
    ]


def get_exhu_allele_counts(format_dict: dict, variant_info: dict) -> list:
    """Return the repeat count of each GT allele of an ExpansionHunter sample, None if missing.

    An alternative allele is counted from its ALT, e.g. <STR25>, as stranger always has. A
    reference allele is counted from REPCN, which has one value per GT allele, e.g. "19/25"
    for GT "0/1", or from INFO REF when REPCN is missing, as on rows split from multi-ALT
    records. REPCN is also the fallback for an ALT without a count.
    """
    gts = split_gt(format_dict["GT"])[0]
    values = split_gt(format_dict.get("REPCN") or ".")[0]
    if len(values) != len(gts):
        values = ["."] * len(gts)

    counts = []
    for allele, value in zip(gts, values):
        count = None
        if allele.isdigit() and 0 < int(allele) <= len(variant_info["alts"]):
            alt_count = NUM.search(variant_info["alts"][int(allele) - 1])
            if alt_count:
                count = int(alt_count.group())
        elif allele == "0" and not _is_int(value):
            value = variant_info["info_dict"].get("REF") or "."
        if count is None and allele != "." and _is_int(value):
            count = int(value)
        counts.append(count)
    return counts


def get_allele_counts(variant_info: dict, repeat_info: dict):
    """Return, for each sample, the pathologic repeat count of each GT allele.

    Missing alleles, e.g. from a "./." call, are None. Reference calls are counted, so that a
    "0/0" call is told apart from a missing one. Returns None when the samples have no GT,
    and the variant ALT alleles are used instead.
    """
    format_dicts = variant_info.get("format_dicts")
    if not format_dicts or not all(format_dict.get("GT") for format_dict in format_dicts):
        return None

    repeat_id = get_repeat_id(variant_info, repeat_info)
    pathologic_struc = repeat_info.get(repeat_id, {}).get("pathologic_struc")

    if any("MC" in format_dict for format_dict in format_dicts):
        return [
            get_trgt_allele_counts(format_dict, pathologic_struc) for format_dict in format_dicts
        ]
    return [get_exhu_allele_counts(format_dict, variant_info) for format_dict in format_dicts]


def format_allele_counts(counts: list) -> str:
    """Format the repeat counts of one sample for the STR_PMC FORMAT field, e.g. "19,." """
    if all(count is None for count in counts):
        return "."
    return ",".join("." if count is None else str(count) for count in counts)


def add_allele_counts_format(variant_info: dict, allele_counts: list) -> None:
    """Add the STR_PMC FORMAT field, with the repeat counts used for STR_STATUS, to each sample."""
    format_fields = variant_info["FORMAT"].split(":")
    if "STR_PMC" not in format_fields:
        variant_info["FORMAT"] = ":".join(format_fields + ["STR_PMC"])
    for format_dict, counts in zip(variant_info["format_dicts"], allele_counts):
        format_dict["STR_PMC"] = format_allele_counts(counts)


def get_trgt_repeat_res(variant_info, repeat_info):
    """Convert target variant info into ExHu count format, splitting entries if needed,
    if they turn out to contain more than one allele or more than one motif.

    The repeat definitions may have information on which motifs are to be counted towards pathogenicity.
    If no such PATHOLOGIC_STRUC info is available, default to use all motif parts.

    Mofif Counts, mc, are strings with alleles separated by comma, and the constituent motif counts
    specified as ints possibly separated by underscore in the case of more complicated motif structure.

    We assume that the order of motifs in the MOTIFS list is preserved both in the
    mc field count, and in PathologicStruc.
    (Otherwise GT would have the index of the MC in the ALT field list if we wanted to be specific.)

    If MC is ".", ref, we append a [0] to the result. This could be improved given a known REF size.
    """

    repeat_id = get_repeat_id(variant_info, repeat_info)

    if not repeat_id in repeat_info:
        LOG.warning("No info for repeat id %s", repeat_id)
        return None

    repeat_res = []
    for format_dict in variant_info["format_dicts"]:
        mc = format_dict.get("MC")
        if not mc:
            continue

        for allele in mc.split(","):
            if allele == ".":
                repeat_res.extend([0])
                continue

            mcs = allele.split("_")

            pathologic_counts = 0
            if len(mcs) > 1:
                pathologic_mcs = repeat_info[repeat_id].get(
                    "pathologic_struc", list(range(len(mcs)))
                )

                for index, count in enumerate(mcs):
                    if index in pathologic_mcs:
                        pathologic_counts += int(count)
            else:
                pathologic_counts = int(allele)
            repeat_res.append(pathologic_counts)
    return repeat_res


def get_info_dict(info_string):
    """Convert an info string to a dictionary

    Args:
        info_string(str): A string that contains the INFO field from a vcf variant

    Returns:
        info_dict(dict): The input converted to a dictionary
    """
    info_dict = {}
    if not info_string:
        return info_dict
    if info_string == ".":
        return info_dict

    for annotation in info_string.split(";"):
        split_annotation = annotation.split("=")
        key = split_annotation[0]
        if len(split_annotation) == 1:
            info_dict[key] = None
            continue
        value = split_annotation[1]
        info_dict[key] = value

    return info_dict


def get_format_dicts(format_string: str, format_sample_strings: list) -> list:
    """
    Convert format declaration string and list of sample format strings into a
    list of format dicts, one dict per individual
    """
    if not format_string:
        return None

    format_fields = format_string.split(":")

    format_dicts = [
        dict(zip(format_fields, individual_format.split(":")))
        for index, individual_format in enumerate(format_sample_strings)
    ]

    return format_dicts


def get_variant_line(variant_info, header_info):
    """Convert variant dictionary back to a VCF formated string

    Args:
        variant_info(dict):
        header_info(list)

    Returns:
        variant_string(str): VCF formatted variant
    """

    info_dict = variant_info["info_dict"]
    if not info_dict:
        variant_info["INFO"] = "."
    else:
        info_list = []
        for annotation in info_dict:
            if info_dict[annotation] is None:
                info_list.append(annotation)
                continue
            info_list.append("=".join([annotation, info_dict[annotation]]))
        variant_info["INFO"] = ";".join(info_list)

    variant_list = []
    for annotation in header_info:
        variant_list.append(variant_info[annotation])

    return "\t".join(variant_list)


def get_individual_index(header_info):
    """Return index for first individual (FORMAT formatted) column in VCF"""

    for index, item in enumerate(header_info):
        if item.startswith("FORMAT"):
            individual_index = index + 1
    return individual_index


def update_decomposed_variant_format_fields(variant_info, header_info, individual_index):
    """
    Update variant_info individual FORMAT fields with information found in the now up to date
    format_dicts. Fields left out of a truncated sample column are written as missing, ".".
    """

    individuals = [individual for individual in header_info[individual_index:]]

    for index, format_dict in enumerate(variant_info["format_dicts"]):
        out_format = []
        for field in variant_info["FORMAT"].split(":"):
            out_format.append(format_dict.get(field, "."))

        variant_info[individuals[index]] = ":".join(out_format)


def get_format_numbers(header_line: str, format_numbers: dict) -> None:
    """Record the Number of a ##FORMAT header line, e.g. {"MC": "."}, in format_numbers."""
    match = re.match(r"##FORMAT=<ID=([^,>]+),Number=([^,>]+)", header_line)
    if match:
        format_numbers[match.group(1)] = match.group(2)


def decompose_format_value(
    value: str, kept_components: list, ploidy: int, number: str | None = None
) -> str:
    """Return the FORMAT value of one sample on a row split from a multi-ALT record.

    Per sample fields (Number=1, e.g. PS) are kept as they are. Per allele fields with one
    value per GT allele, like TRGT MC and AL, keep the values of the GT alleles on this row
    (the reference and this ALT) in GT order, and get "." for the others, e.g. MC "25,60"
    for GT "1/2" becomes "25,." and ".,60". A value with no kept allele becomes ".".
    """
    if number == "1":
        return value

    values = value.split(",")
    if len(values) == ploidy:
        kept_values = [
            values[component] if component in kept_components else "."
            for component in range(ploidy)
        ]
        if all(kept_value == "." for kept_value in kept_values):
            return "."
        return ",".join(kept_values)

    # A single value per sample, without a header to tell what it is
    if len(values) == 1 and kept_components:
        return value
    return "."


def decompose_var(variant_info, format_numbers: dict | None = None):
    """
    Decompose variant with more than one alt into multiple ones, with mostly the same info except on GT and ALT.

    Make new resulting variant info lines, copied from original but with decomposable fields replaced appropriately.

    The index of the alt is also the number (-1) at the corresponding position in the GT field. Note 0-base in GT for
    reference. GT alleles of other ALTs become "." on the row, e.g. GT "1/2" becomes "1/." and "./1".

    Per allele FORMAT values keep one value per GT allele, in GT order, so that they stay aligned with GT.
    Values of the reference allele are kept, and values of alleles not on the row become ".".
    See decompose_format_value. format_numbers maps FORMAT IDs to their header Number.
    """
    format_numbers = format_numbers or {}

    result_variants = []
    for index, alt in enumerate(variant_info["alts"]):
        result_variants.append(copy.deepcopy(variant_info))
        result_variants[index]["ALT"] = variant_info["alts"][index]

    for index, alt in enumerate(variant_info["alts"]):
        for individual_index, format_dict in enumerate(variant_info["format_dicts"]):
            gts, sep = split_gt(format_dict["GT"])

            kept_components = []
            updated_fields = []
            for gt_component, decomposed_field in enumerate(gts):
                if decomposed_field == "0":
                    kept_components.append(gt_component)
                    updated_fields.append(decomposed_field)
                elif decomposed_field.isdigit() and int(decomposed_field) == index + 1:
                    # this is the variant component
                    kept_components.append(gt_component)
                    updated_fields.append("1")
                else:
                    # uncalled component, or a component of another ALT
                    updated_fields.append(".")

            result_format_dict = result_variants[index]["format_dicts"][individual_index]
            result_format_dict["GT"] = sep.join(updated_fields)

            for field, individual_value in format_dict.items():
                if field == "GT":
                    continue
                result_format_dict[field] = decompose_format_value(
                    individual_value, kept_components, len(gts), format_numbers.get(field)
                )

    return result_variants


def is_recessive(inheritance_mode) -> bool:
    """Return True if all inheritance modes of a locus are autosomal recessive, "AR".

    A locus with no mode, or with any other mode, is treated as dominant, so that a single
    expanded allele is enough to flag it. This includes X-linked recessive (XR) loci, as a
    heterozygous female, e.g. with an FMR1 full mutation, may be affected and needs triage.
    """
    if not inheritance_mode:
        return False
    if isinstance(inheritance_mode, str):
        inheritance_mode = re.split(r"[/,]", inheritance_mode)
    return all(mode.strip() in RECESSIVE_INHERITANCE_MODES for mode in inheritance_mode)


def get_repeat_severity(count: int, normal_max: int, pathologic_min: int) -> str:
    """Return normal, pre_mutation or full_mutation for a repeat count."""
    if count <= normal_max:
        return "normal"
    if count < pathologic_min:
        return "pre_mutation"
    return "full_mutation"


def merge_allele_counts(rows_allele_counts: list) -> list:
    """Merge the allele counts of the rows of one locus, per sample and GT allele.

    A locus can be spread over several rows, e.g. GT 1/2 split into 1/. and ./1, or the rows of
    a merged family VCF, where a sample is ./. on the rows of other samples' alleles. A GT allele
    is called if it has a count on any row, e.g. [25, None] and [None, 60] give [25, 60].
    """
    merged = []
    for sample_rows in zip(*rows_allele_counts):
        ploidy = max(len(counts) for counts in sample_rows)
        sample_counts = [None] * ploidy
        for counts in sample_rows:
            for index, count in enumerate(counts):
                if sample_counts[index] is None:
                    sample_counts[index] = count
        merged.append(sample_counts)
    return merged


def get_sample_locus_status(
    counts: list, normal_max: int, pathologic_min: int, recessive: bool = False
) -> str:
    """Return the locus status of one sample from the repeat counts of its GT alleles.

    The number of expected alleles is the GT ploidy, e.g. one for a male on chrX. A missing
    allele, None, means that a normal locus can't be confirmed:

    - dominant loci: the most severe called allele, or missing if all called alleles are
      normal but some are not called.
    - recessive (AR) loci, with two expected alleles: the least severe
      allele of two, as both must be expanded. One normal allele is enough for normal, and one
      normal and one expanded allele give carrier. An expanded allele with a missing allele
      gives the severity of the expansion, as it may be biallelic.
    """
    called = [count for count in counts if count is not None]
    if not called:
        return "missing"

    severities = sorted(
        (get_repeat_severity(count, normal_max, pathologic_min) for count in called),
        key=lambda severity: LOCUS_RANK_SCORE[severity],
    )
    least_severe, most_severe = severities[0], severities[-1]
    complete = len(called) == len(counts)

    if not recessive or len(counts) == 1:
        if most_severe == "normal" and not complete:
            return "missing"
        return most_severe

    if least_severe == "normal":
        return "carrier" if most_severe != "normal" else "normal"
    if not complete:
        return most_severe
    return least_severe


def annotate_locus(locus_rows: list, sample_names: list) -> None:
    """Add the locus status to the rows of one locus, from all its rows and samples.

    locus_rows are (variant_info, repeat_data) tuples of the rows of a locus with allele counts.
    Each row gets the locus status (STR_LOCUS_STATUS) and the locus RankScore, and the
    samples that are not normal are listed in STR_LOCUS_REASON. Each sample gets its own status
    (STR_SAMPLE_STATUS) and number of called alleles (STR_ALLELES_CALLED) at the locus.
    """
    repeat_data = locus_rows[0][1]
    merged_counts = merge_allele_counts([data["allele_counts"] for _, data in locus_rows])

    sample_statuses = [
        get_sample_locus_status(
            counts, repeat_data["lower"], repeat_data["upper"], repeat_data["recessive"]
        )
        for counts in merged_counts
    ]
    locus_status = max(sample_statuses, key=lambda status: LOCUS_RANK_SCORE[status])

    reasons = [
        f"{name} {status}, {sum(count is not None for count in counts)} of {len(counts)} alleles called"
        for name, status, counts in zip(sample_names, sample_statuses, merged_counts)
        if status != "normal"
    ]

    for variant_info, data in locus_rows:
        info_dict = variant_info["info_dict"]
        info_dict["STR_LOCUS_STATUS"] = locus_status
        if reasons:
            info_dict["STR_LOCUS_REASON"] = format_info_value(reasons)
        family_id = info_dict["RankScore"].split(":", 1)[0]
        info_dict["RankScore"] = f"{family_id}:{LOCUS_RANK_SCORE[locus_status]}"

        format_fields = variant_info["FORMAT"].split(":")
        for field in ("STR_SAMPLE_STATUS", "STR_ALLELES_CALLED"):
            if field not in format_fields:
                format_fields.append(field)
        variant_info["FORMAT"] = ":".join(format_fields)
        for format_dict, status, counts in zip(
            variant_info["format_dicts"], sample_statuses, merged_counts
        ):
            format_dict["STR_SAMPLE_STATUS"] = status
            format_dict["STR_ALLELES_CALLED"] = str(sum(count is not None for count in counts))
