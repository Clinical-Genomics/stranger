# Change Log
All notable changes to this project will be documented in this file.
This project adheres to [Semantic Versioning](http://semver.org/).

## [unreleased]
### Added
- VCF header lines with the stranger version and command line (file names without directories), `##strangerVersion` and `##strangerCommand` (#132)
- `STR_PMC` FORMAT field with the repeat count of each GT allele used for `STR_STATUS`, `.` for a missing allele (#130)
- Locus status from all rows of a locus, in `STR_LOCUS_STATUS` with a `STR_LOCUS_REASON`, and per sample in the `STR_SAMPLE_STATUS` and `STR_ALLELES_CALLED` FORMAT fields. A locus with alleles that are not called is `missing` rather than `normal`, and an autosomal recessive (AR) locus with one expanded and one normal allele is `carrier`. X-linked recessive (XR) loci are assessed as dominant, so that e.g. a female FMR1 premutation keeps its status (#131)
### Changed
- Write list catalog annotations as comma-separated INFO values, declared `Number=.`: `PathologicStruc` (now `Type=Integer`, e.g. `0,1,2,6` instead of `[0, 1, 2, 6]`) and `InheritanceMode` (#125)
- Percent-encode catalog annotation INFO values (`urllib.parse.quote`), e.g. `SourceDisplay=GeneReviews%20Internet%202019-11-07` (#125)
- `RankScore` follows the locus status, so all rows of a locus share it, e.g. a row with a normal allele ranks as a full mutation found on another row of the locus (#131)
### Fixed
- Stop annotating the `Struc` catalog key, a leftover written without an INFO header and duplicating TRGT `STRUC` (#125)
- Keep per allele FORMAT values, e.g. TRGT `MC` and `AL`, in GT order when splitting multi-ALT records, e.g. `MC=25,.` for GT `1/.`, and keep reference allele values (#130)
- A missing allele (`.`) is no longer counted as 0 repeats, and reference calls are counted with their repeat count, from `MC`, `REPCN` or INFO `REF` (#130)

## [0.10.2]
### Changed
- Drop support for Python 3.9

## [0.10.1]
### Fixed
- Prevent malformed GT fields by preserving `0` REF alleles during TRGT multi-ALT decomposition
- VCF header to show STR_STATUS as 1 instead of A as this is most severe status as of 0.9.5
    
## [0.10.0]
### Added
- Support for phased genotypes
### Changed
- Update GitHub actions automation workflows
### Fixed
- `IndexError` when FORMAT fields contain only a single value

## [0.9.5]
### Added
- More tests for trgt repeats parsing
### Changed
- Updated build actions, set Docker build provenance, use two-stage build and a non-root user for Docker image
### Fixed
- Set STR_STATUS to most severe consequence for given repeat strings (TRGT decompose)
- More TRGT PathologicStruc locus annotations to demo resources
- Always check and export TRGT repeat keys as well
- Motif counts for TRGT alleles erroneously summed
- TRID for a couple of STRchive style entries with "_" need exact matching since the gene id alone is not unique

## [0.9.4]
### Fixed
- Bug with no ref on multi-allele FORMAT decompose

## [0.9.3]
### Fixed
- Switch build system to uv-hatchling
- Version from importlib metadata

## [0.9.2]
### Fixed
- Use codecov badge and fix scout link on README page
- Added a test for TRGT MCs set to `.`
- Added CLI test for TRGT file
- Codecov upload hidden artifact issue
- Incorrect multisample, multiallele FORMAT output
- Write unannotated entries (not in definition file) to output (reverted to pre-0.9 behaviour)

## [0.9.1]
### Added
- Added github action test and release workflows
### Fixed
- Docs for TRGT annotation
- Fallback setting allele size to 0 if MC is only set to "." and TRGT annotation requested

## [0.9.0]
- Add Docker image
- Parse TRGT VCFs - in particular, decompose and parse FORMAT.MC
- Bring in updated loci references from raredisese reference-files
- Fix processing TRGT VCFs with missing MC and TRIDs without underscore [#59](https://github.com/Clinical-Genomics/stranger/pull/59)
- Updates to pathogenic motifs for two loci: RFC1, RAPGEF2

## [0.8.1]
Fix DAB1 pathologic repeat unit name
Update POLG coords, quite a bit on hg38

## [0.8.0]
Off by one error on PathogenticMin output. All affected have at least been cautioned pre_mutation with proper size.
Added script to check HGNCId-symbol correspondence against genenames.org.
Added script to compare two variant_catalogs and warn on disagreeing field items.
Sync min/max between hg19, hg38 for ATN1, DMPK, FMR1 and TBP.Update BEAN1 documentation reference.
Update PABPN1 source tag.
Update GLS and RFC1 hg19 coordinates (zero based off by one).
Update NIPA1 locus definition updating hg19 to the current ExHu one.
Update ARX and SOX3 0-based off by one. Usually unproblematic, but gives ugly gap on REViewer alignments.
Update HTT PathogenicMin and NormalMax so already reduced penetrance are pathogenic - and mark intermediate pre_mutation.
Update pathologic region annotation on (mostly hg38 liftOver) loci affecting alternate region naming for ATXN7, ATXN8OS, FXN, HTT, CNBP, NOP56.
Update DAB1 repeat unit (revcomp) and off by one coordinates.

## [0.7.1]
Update rank score model.

## [0.7]
Add a family_id option and print to RankScore elements.

## [0.6.1]
Updated hg38/grch38 variant catalog.

## [0.6]
Add InheritanceMode, DisplayRU, Source and SweGen keys to variant catalog and annotate them out.
Update variant catalog to match ExHu v4.
Update variant catalog to tentatively include GeneReviews entries.

## [0.5.6]
Add a simple rank score.
Template adding references to variant_catalog.

## [0.5.5]
Add normal and pathologic limits for each variant to the VCF
Update variant catalog to match ExHu v3.1.2.

## [0.5.4]
Update Manifest to include json resource file.

## [0.5.3]
Allow both REPID naming systems.
Make json file default, and include as a resource in the PyPi distribution.
Update normal range for AFF2 and TBP.

## [0.5.2]
Fixed REPID naming back to match final ExHu v3.0.

## [0.5.1]
Added PyPi badge to README.md.
Added disease name for OPMD.

## [0.5]
Added pathogenicity boundaries for PHOX3B, TCF4, DIP2B.
Added POLG repeat on request.
Fix repid naming for ExpansionHunter v3 RC.
