RANK_SCORE = {"normal": 10, "pre_mutation": 20, "full_mutation": 30}

# Locus level statuses. A missing allele could hide an expansion, so it ranks above a carrier of
# a recessive expansion, who is known not to be affected.
LOCUS_RANK_SCORE = {
    "normal": 10,
    "carrier": 12,
    "missing": 15,
    "pre_mutation": 20,
    "full_mutation": 30,
}

# X-linked recessive (XR) loci are assessed as dominant: a female with one expanded allele keeps
# the status of the expansion, as e.g. a female FMR1 full mutation or premutation needs triage.
RECESSIVE_INHERITANCE_MODES = {"AR"}

ANNOTATE_REPEAT_KEYS_EXHU = [
    "HGNCId",
    "InheritanceMode",
    "DisplayRU",
    "SourceDisplay",
    "Source",
    "SourceId",
    "SweGenMean",
    "SweGenStd",
    "Disease",
]

ANNOTATE_REPEAT_KEYS_TRGT = [
    "HGNCId",
    "InheritanceMode",
    "DisplayRU",
    "SourceDisplay",
    "Source",
    "SourceId",
    "Disease",
    "PathologicStruc",
]

ANNOTATE_REPEAT_KEYS = list(set(ANNOTATE_REPEAT_KEYS_EXHU + ANNOTATE_REPEAT_KEYS_TRGT))
