import pytest

from stranger.utils import (
    decompose_var,
    format_allele_counts,
    format_info_value,
    get_exhu_allele_counts,
    get_repeat_info,
    get_trgt_allele_counts,
    get_trgt_repeat_res,
    parse_repeat_file,
)


def test_parse_repeat_file(repeats_file_handle):
    ## GIVEN a file handle with repeat lines
    ## WHEN parsing the repeat info
    repeats_info = parse_repeat_file(repeats_file_handle)

    ## THEN assert that there are some repeat info returned
    assert repeats_info


def test_parse_repeat_json_file(repeats_json_handle):
    ## GIVEN a file handle with repeat json lines
    ## WHEN parsing the repeat info json
    repeats_info = parse_repeat_file(repeats_json_handle, "json")

    ## THEN assert that some repeat info was returned
    assert repeats_info


def test_parse_repeat_line():
    ## GIVEN a some repeat info lines
    repeats_info_lines = [
        "#hgnc_id	hgnc_symbol	repid	ru	normal_max	pathologic_min	disease",
        "10548	ATXN1	ATXN1	CAG	35	45	SCA1",
    ]
    ## WHEN parsing the repeat info
    repeats_info = parse_repeat_file(repeats_info_lines)

    ## THEN assert that the expected repeat info is there
    assert "ATXN1" in repeats_info
    ## THEN assert that the hgnc_id is there
    assert repeats_info["ATXN1"]["hgnc_id"] == 10548
    assert repeats_info["ATXN1"]["hgnc_symbol"] == "ATXN1"
    assert repeats_info["ATXN1"]["repid"] == "ATXN1"
    assert repeats_info["ATXN1"]["ru"] == "CAG"
    assert repeats_info["ATXN1"]["normal_max"] == 35
    assert repeats_info["ATXN1"]["pathologic_min"] == 45
    assert repeats_info["ATXN1"]["disease"] == "SCA1"


def test_parse_malformaed_repeat_line():
    ## GIVEN a some malformed repeat info lines
    repeats_info_lines = [
        "#hgnc_id	hgnc_symbol	repid	ru	normal_max	pathologic_min	disease",
        "10548	ATXN1",
    ]
    ## WHEN parsing the repeat info
    ## THEN assert that an exception is raised
    with pytest.raises(SyntaxError):
        repeats_info = parse_repeat_file(repeats_info_lines)


def test_parse_malformaed_repeat_line_wrong_value():
    ## GIVEN a some malformed repeat info lines
    repeats_info_lines = [
        "#hgnc_id	hgnc_symbol	repid	ru	normal_max	pathologic_min	disease",
        "10548	ATXN1	ATXN1	CAG	hello	45	SCA1",
    ]
    ## WHEN parsing the repeat info
    ## THEN assert that an exception is raised
    with pytest.raises(ValueError):
        repeats_info = parse_repeat_file(repeats_info_lines)


def test_get_trgt_repeat_res(repeats_json_handle):
    # GIVEN repeats info from a JSON file
    repeats_info = parse_repeat_file(repeats_json_handle, "json")

    # GIVEN that the parsing returns a set pathologic_struc
    assert repeats_info["HTT"]["PathologicStruc"]
    assert repeats_info["HTT"]["pathologic_struc"] == [0]

    # GIVEN a variant
    variant_info = {
        "info_dict": {
            "TRID": "HTT",
            "END": "3074966",
            "MOTIFS": "CAG,CCG",
            "STRUC": "(CAG)nCAACAG(CCG)n",
            "FOUND_IN": "TRGT",
        },
        "format_dicts": [{"MC": "27_9, 32_9"}],
    }

    # WHEN parsing repeat results

    repeat_res = get_trgt_repeat_res(variant_info, repeats_info)
    assert repeat_res == [27, 32]


def test_get_trgt_repeat_res_single_mc(repeats_json_handle):
    # GIVEN repeats info from a JSON file
    repeats_info = parse_repeat_file(repeats_json_handle, "json")

    # GIVEN that the parsing returns a set pathologic_struc
    assert repeats_info["HTT"]["PathologicStruc"]
    assert repeats_info["HTT"]["pathologic_struc"] == [0]

    variant_info = {
        "info_dict": {
            "TRID": "HTT",
            "END": "3074966",
            "MOTIFS": "CAG,CCG",
            "STRUC": "(CAG)nCAACAG(CCG)n",
            "FOUND_IN": "TRGT",
        },
        "format_dicts": [{"MC": "27_9"}],
    }

    repeat_res = get_trgt_repeat_res(variant_info, repeats_info)
    assert repeat_res == [27]


def test_single_value_format_fields():
    # GIVEN a variant with multiple ALT alleles and some single-value FORMAT fields
    variant_info = {
        "alts": ["A", "C"],
        "format_dicts": [{"AL": "54,54", "GT": "1/2", "PS": ".", "SDP": "5"}],
    }

    # WHEN decomposing the variant
    decomposed = decompose_var(variant_info)

    # THEN assert that the decomposition is correct
    assert len(decomposed) == 2

    # THEN check GT decomposition
    gts = [variant["format_dicts"][0]["GT"] for variant in decomposed]
    assert gts == ["1/.", "./1"]

    # THEN check that single-value fields are preserved
    for decomposed_variant in decomposed:
        first_sample_format = decomposed_variant["format_dicts"][0]
        assert first_sample_format["PS"] == "."
        assert first_sample_format["SDP"] == "5"

    # THEN per allele fields keep one value per GT allele, aligned with GT
    assert [variant["format_dicts"][0]["AL"] for variant in decomposed] == ["54,.", ".,54"]


@pytest.mark.parametrize(
    "gt, mc, expected_gts, expected_mcs",
    [
        # reference values are kept on every row
        ("0/1", "19,25", ["0/1", "0/."], ["19,25", "19,."]),
        ("0/2", "19,60", ["0/.", "0/1"], ["19,.", "19,60"]),
        ("1/2", "25,60", ["1/.", "./1"], ["25,.", ".,60"]),
        ("0/0", "19,19", ["0/0", "0/0"], ["19,19", "19,19"]),
        # a sample without alleles on the row gets a missing value
        ("2/2", "60,60", ["./.", "1/1"], [".", "60,60"]),
        ("./.", ".", ["./.", "./."], [".", "."]),
        # haploid calls
        ("2", "60", [".", "1"], [".", "60"]),
        ("1|2", "25,60", ["1|.", ".|1"], ["25,.", ".,60"]),
    ],
)
def test_decompose_var_aligns_per_allele_values_with_gt(gt, mc, expected_gts, expected_mcs):
    """Test that per allele FORMAT values stay in GT order when splitting multi-ALT records"""
    # GIVEN a TRGT record with two ALTs, a per allele MC and a per sample PS
    variant_info = {
        "alts": ["A", "C"],
        "format_dicts": [{"GT": gt, "MC": mc, "PS": "5"}],
    }

    # WHEN decomposing it, knowing the FORMAT header Numbers
    decomposed = decompose_var(variant_info, {"GT": "1", "MC": ".", "PS": "1"})

    # THEN each row has the GT alleles of its ALT, and the MC values of those alleles
    assert [variant["format_dicts"][0]["GT"] for variant in decomposed] == expected_gts
    assert [variant["format_dicts"][0]["MC"] for variant in decomposed] == expected_mcs
    # AND the per sample field is kept on every row
    assert [variant["format_dicts"][0]["PS"] for variant in decomposed] == ["5", "5"]


@pytest.mark.parametrize(
    "format_dict, expected",
    [
        ({"GT": "0/1", "MC": "19,25"}, [19, 25]),
        ({"GT": "0/0", "MC": "19,19"}, [19, 19]),
        ({"GT": "./.", "MC": "."}, [None, None]),
        ({"GT": ".", "MC": "."}, [None]),
        ({"GT": "1/.", "MC": "25,."}, [25, None]),
        ({"GT": "./1", "MC": ".,60"}, [None, 60]),
        ({"GT": "0/1", "MC": "0,25"}, [0, 25]),
        # pathologic motifs only, from PathologicStruc [0]
        ({"GT": "0/1", "MC": "19_9,40_9"}, [19, 40]),
        # a single MC value from older stranger versions, not assigned to a GT allele
        ({"GT": "0/1", "MC": "25"}, [25]),
        ({"MC": "27_9"}, [27]),
    ],
)
def test_get_trgt_allele_counts(format_dict, expected):
    """Test TRGT repeat counts per GT allele, with missing alleles kept as None"""
    assert get_trgt_allele_counts(format_dict, [0]) == expected


@pytest.mark.parametrize(
    "alts, format_dict, expected",
    [
        (["."], {"GT": "0/0", "REPCN": "20/20"}, [20, 20]),
        (["<STR60>"], {"GT": "0/1", "REPCN": "20/60"}, [20, 60]),
        (["<STR25>", "<STR60>"], {"GT": "1/2", "REPCN": "25/60"}, [25, 60]),
        (["<STR25>"], {"GT": "1", "REPCN": "25"}, [25]),
        (["."], {"GT": "0", "REPCN": "20"}, [20]),
        (["."], {"GT": "./.", "REPCN": "./."}, [None, None]),
        (["."], {"GT": ".", "REPCN": "."}, [None]),
        # rows split from multi-ALT records have no REPCN
        (["<STR59>"], {"GT": "1/.", "REPCN": "."}, [59, None]),
        (["<STR67>"], {"GT": "./1", "REPCN": "."}, [None, 67]),
        # reference counted from INFO REF without REPCN
        (["<STR59>"], {"GT": "0/1", "REPCN": "."}, [20, 59]),
        (["."], {"GT": "0/0"}, [20, 20]),
    ],
)
def test_get_exhu_allele_counts(alts, format_dict, expected):
    """Test ExpansionHunter repeat counts per GT allele, with missing alleles kept as None"""
    variant_info = {"alts": alts, "info_dict": {"REPID": "FMR1", "REF": "20"}}
    assert get_exhu_allele_counts(format_dict, variant_info) == expected


def test_get_repeat_info_counts_reference_calls():
    """Test that a reference call is classified from its repeat count, not as 0"""
    # GIVEN a locus where the reference allele is longer than NormalMax
    repeat_info = {"LOCUS": {"normal_max": 10, "pathologic_min": 30}}
    variant_info = {
        "info_dict": {"REPID": "LOCUS", "REF": "15"},
        "alts": ["."],
        "format_dicts": [{"GT": "0/0", "REPCN": "15/15"}],
    }

    # WHEN getting the repeat info
    repeat_data = get_repeat_info(variant_info, repeat_info)

    # THEN the reference call counts towards the status
    assert repeat_data["most_severe_repeat_string"] == "pre_mutation"
    assert repeat_data["allele_counts"] == [[15, 15]]


def test_get_repeat_info_missing_call():
    """Test that a missing call is kept apart from a reference call, with a normal status"""
    # GIVEN a locus where no sample has a call
    repeat_info = {"LOCUS": {"normal_max": 10, "pathologic_min": 30}}
    variant_info = {
        "info_dict": {"REPID": "LOCUS", "REF": "15"},
        "alts": ["."],
        "format_dicts": [{"GT": "./.", "REPCN": "./."}],
    }

    # WHEN getting the repeat info
    repeat_data = get_repeat_info(variant_info, repeat_info)

    # THEN the alleles are missing, and the status stays normal until #129
    assert repeat_data["allele_counts"] == [[None, None]]
    assert repeat_data["most_severe_repeat_string"] == "normal"


@pytest.mark.parametrize(
    "counts, expected",
    [([19, 25], "19,25"), ([25, None], "25,."), ([None, None], "."), ([0], "0"), ([], ".")],
)
def test_format_allele_counts(counts, expected):
    assert format_allele_counts(counts) == expected


def test_phased_gt():
    # Given a variant with phased GT
    variant_info = {
        "alts": ["A", "C"],
        "format_dicts": [
            {
                "GT": "1|2",
            }
        ],
    }

    # WHEN decomposing the variant
    decomposed = decompose_var(variant_info)

    # THEN assert we have phased GTs after decomposition
    gts = [variant["format_dicts"][0]["GT"] for variant in decomposed]
    assert gts == ["1|.", ".|1"]


def test_multiallelic_gt_with_reference_allele():
    # GIVEN a variant with a reference allele and one ALT allele in GT
    variant_info = {
        "alts": ["A", "C"],
        "format_dicts": [{"GT": "0/2"}],
    }

    # WHEN decomposing the variant
    decomposed = decompose_var(variant_info)

    # THEN keep the reference allele intact when splitting GT
    gts = [variant["format_dicts"][0]["GT"] for variant in decomposed]
    assert gts == ["0/.", "0/1"]


def test_multiallelic_phased_gt_with_reference_allele():
    # GIVEN a phased variant with a reference allele and one ALT allele in GT
    variant_info = {
        "alts": ["A", "C"],
        "format_dicts": [{"GT": "0|2"}],
    }

    # WHEN decomposing the variant
    decomposed = decompose_var(variant_info)

    # THEN keep the reference allele intact when splitting GT
    gts = [variant["format_dicts"][0]["GT"] for variant in decomposed]
    assert gts == ["0|.", "0|1"]


@pytest.mark.parametrize(
    "value, expected",
    [
        ("AD", "AD"),
        ("GeneReviews Internet 2019-11-07", "GeneReviews%20Internet%202019-11-07"),
        ("Paucar, Nilsson, Engvall et al", "Paucar%2C%20Nilsson%2C%20Engvall%20et%20al"),
        ("a;b=c:d%e", "a%3Bb%3Dc%3Ad%25e"),
        ("tab\tnewline\n\r", "tab%09newline%0A%0D"),
        ("(CAG)n", "%28CAG%29n"),
        ("Müller", "M%C3%BCller"),
        ("AD/AR", "AD/AR"),
        ("-1.5", "-1.5"),
        (10548, "10548"),
        (12.5, "12.5"),
        ([0, 1, 2, 6], "0,1,2,6"),
        ([0], "0"),
        (["AD", "AR"], "AD,AR"),
        (["a b", "c,d"], "a%20b,c%2Cd"),
    ],
)
def test_format_info_value(value, expected):
    """Test that catalog values are written as valid VCF INFO values"""
    # GIVEN a catalog value
    # WHEN formatting it for an INFO field
    # THEN lists are comma separated, and reserved, whitespace and non-ASCII characters
    # percent-encoded
    assert format_info_value(value) == expected


def test_get_repeat_info_info_values():
    """Test that list and free text catalog annotations are formatted as valid INFO values"""
    # GIVEN catalog info for a locus with a list PathologicStruc and InheritanceMode,
    # and a SourceDisplay with spaces and commas
    repeat_info = {
        "HTT": {
            "normal_max": 26,
            "pathologic_min": 36,
            "PathologicStruc": [0, 1, 2, 6],
            "pathologic_struc": [0, 1, 2, 6],
            "InheritanceMode": ["AD", "AR"],
            "SourceDisplay": "Paucar, Nilsson, Engvall et al",
            "HGNCId": 4851,
        }
    }
    variant_info = {"info_dict": {"REPID": "HTT"}, "alts": ["<STR40>"]}

    # WHEN getting the repeat info for the variant
    repeat_data = get_repeat_info(variant_info, repeat_info)

    # THEN the values are formatted for the INFO field
    assert repeat_data["PathologicStruc"] == "0,1,2,6"
    assert repeat_data["InheritanceMode"] == "AD,AR"
    assert repeat_data["SourceDisplay"] == "Paucar%2C%20Nilsson%2C%20Engvall%20et%20al"
    assert repeat_data["HGNCId"] == "4851"
    # AND the status is still computed from the catalog
    assert repeat_data["most_severe_repeat_string"] == "full_mutation"
