"""Main application for FastAPI."""

import datetime
import logging
import traceback
from collections.abc import AsyncGenerator
from contextlib import asynccontextmanager
from enum import Enum
from typing import Annotated, Literal
from urllib.parse import unquote

from bioutils.exceptions import BioutilsError
from cool_seq_tool.mappers.feature_overlap import FeatureOverlap, FeatureOverlapError
from cool_seq_tool.schemas import Assembly, CoordinateType
from fastapi import FastAPI, Query
from fastapi.openapi.models import Example
from ga4gh.vrs import __version__ as vrs_python_version
from ga4gh.vrs import models
from ga4gh.vrs.dataproxy import DataProxyValidationError
from hgvs.exceptions import HGVSError
from pydantic import ValidationError

from variation import __version__
from variation.cat_vrs.canonical_allele import (
    CanonicalAlleleService,
    build_canonical_allele,
)
from variation.cat_vrs.protein_sequence_consequence import (
    ProteinSequenceConsequenceService,
    build_protein_sequence_consequence,
)
from variation.log_config import configure_logging
from variation.query import QueryHandler
from variation.schemas import NormalizeService, ServiceMeta, ToVRSService
from variation.schemas.copy_number_schema import (
    AmplificationToCxVarService,
    ParsedToCnVarQuery,
    ParsedToCnVarService,
    ParsedToCxVarQuery,
    ParsedToCxVarService,
)
from variation.schemas.gnomad_vcf_to_protein_schema import GnomadVcfToProteinService
from variation.schemas.hgvs_to_copy_number_schema import (
    HgvsToCopyNumberChangeService,
    HgvsToCopyNumberCountService,
)
from variation.schemas.normalize_response_schema import (
    HGVSDupDelModeOption,
    TranslateIdentifierService,
)
from variation.schemas.service_info import (
    ServiceInfo,
    ServiceOrganization,
    ServiceType,
)
from variation.schemas.service_schema import (
    ClinVarAssembly,
    FeatureOverlapService,
    ToCdnaService,
    ToGenomicService,
)
from variation.schemas.vrs_python_translator_schema import (
    TranslateFromFormat,
    TranslateFromQuery,
    TranslateFromService,
    TranslateToHGVSQuery,
    TranslateToQuery,
    TranslateToService,
    VrsPythonMeta,
)

_logger = logging.getLogger(__name__)


class Tag(Enum):
    """Define tag names for endpoints"""

    MAIN = "Main"
    META = "Meta"
    SEQREPO = "SeqRepo"
    TO_PROTEIN_VARIATION = "To Protein Variation"
    VRS_PYTHON = "VRS-Python"
    TO_COPY_NUMBER_VARIATION = "To Copy Number Variation"
    ALIGNMENT_MAPPER = "Alignment Mapper"
    FEATURE_OVERLAP = "Feature Overlap"


query_handler = QueryHandler()
feature_overlap = FeatureOverlap(query_handler.seqrepo_access)


@asynccontextmanager
async def lifespan(app: FastAPI) -> AsyncGenerator:  # noqa: ARG001
    """Configure FastAPI instance lifespan.

    :param app: FastAPI app instance
    :return: async context handler
    """
    configure_logging()
    yield


app = FastAPI(
    title="The VICC Variation Normalizer",
    description="Services and guidelines for normalizing variations.",
    version=__version__,
    contact={
        "name": "Alex H. Wagner",
        "email": "Alex.Wagner@nationwidechildrens.org",
        "url": "https://www.nationwidechildrens.org/specialties/institute-for-genomic-medicine/research-labs/wagner-lab",
    },
    license_info={
        "name": "MIT",
        "url": "https://github.com/cancervariants/variation-normalization/blob/main/LICENSE",
    },
    docs_url="/variation",
    openapi_url="/variation/openapi.json",
    swagger_ui_parameters={"tryItOutEnabled": True},
)


@app.get("/variation/service-info", tags=[Tag.META])
def service_info() -> ServiceInfo:
    """Return GA4GH service metadata for the Variation Normalizer.

    :return: Service metadata, including VRS and Cat-VRS specification versions
        and the Cat-VRS Python package version.
    """
    return ServiceInfo(
        organization=ServiceOrganization(),
        type=ServiceType(),
    )


translate_summary = (
    "Translate a HGVS, gnomAD VCF and Free Text descriptions to VRS variation(s)."
)
translate_description = (
    "Translate a human readable variation description to "
    "VRS variation(s)."
    " Performs fully-justified allele normalization. "
    " Does not do any liftover operations or make any inferences "
    "about the query."
)
translate_response_description = "A  response to a validly-formed query."
q_description = "HGVS, gnomAD VCF or Free Text description on GRCh37 or GRCh38 assembly"
q_examples: dict[str, Example] = {
    "free_text_protein": {
        "summary": "Free text protein substitution",
        "value": "BRAF V600E",
    },
    "hgvs_protein": {
        "summary": "HGVS protein substitution",
        "value": "NP_004324.2:p.Val600Glu",
    },
    "hgvs_cdna": {
        "summary": "HGVS cDNA substitution",
        "value": "NM_004333.4:c.1799T>A",
    },
    "hgvs_genomic": {
        "summary": "HGVS genomic substitution (GRCh37)",
        "value": "NC_000007.13:g.140453136A>T",
    },
    "gnomad_vcf": {
        "summary": "gnomAD VCF substitution (GRCh38)",
        "value": "7-140753336-A-T",
    },
    "free_text_deletion": {
        "summary": "Free text protein deletion",
        "value": "EGFR L747_T751del",
    },
    "hgvs_genomic_duplication": {
        "summary": "HGVS genomic duplication",
        "value": "NC_000003.12:g.49531262dup",
    },
    "amplification": {
        "summary": "Free text amplification",
        "value": "BRAF amplification",
    },
}


@app.get(
    "/variation/to_vrs",
    summary=translate_summary,
    response_model_exclude_none=True,
    response_description=translate_response_description,
    description=translate_description,
    tags=[Tag.MAIN],
)
async def to_vrs(
    q: Annotated[str, Query(description=q_description, openapi_examples=q_examples)],
) -> ToVRSService:
    """Translate a HGVS, gnomAD VCF and Free Text descriptions to VRS variation(s).
    Performs fully-justified allele normalization. Does not do any liftover operations
    or make any inferences about the query.

    :param q: HGVS, gnomAD VCF or Free Text description on GRCh37 or GRCh38 assembly
    :return: ToVRSService model for variation
    """
    return await query_handler.to_vrs_handler.to_vrs(unquote(q))


normalize_summary = (
    "Normalizes and translates a HGVS, gnomAD VCF or Free Text description on GRCh37 "
    "or GRCh38 assembly to a single VRS Variation."
)
normalize_response_description = "A response to a validly-formed query."
normalize_description = (
    "Normalizes and translates a human readable variation description to a single VRS "
    "Variation. Performs fully-justified allele normalization. Will liftover to GRCh38 "
    "and aligns to a priority transcript. Will make inferences about the query."
)
q_description = "HGVS, gnomAD VCF or Free Text description on GRCh37 or GRCh38 assembly"
hgvs_dup_del_mode_decsr = (
    "This parameter determines how to interpret HGVS dup/del expressions in VRS."
)


@app.get(
    "/variation/normalize",
    summary=normalize_summary,
    response_model_exclude_none=True,
    response_description=normalize_response_description,
    description=normalize_description,
    tags=[Tag.MAIN],
)
async def normalize(
    q: Annotated[str, Query(description=q_description, openapi_examples=q_examples)],
    hgvs_dup_del_mode: Annotated[
        HGVSDupDelModeOption | None, Query(description=hgvs_dup_del_mode_decsr)
    ] = HGVSDupDelModeOption.DEFAULT,
    baseline_copies: Annotated[
        int | None,
        Query(
            description="Baseline copies for HGVS duplications and deletions represented as Copy Number Count Variation",
        ),
    ] = None,
    copy_change: Annotated[
        models.CopyChange | None,
        Query(
            description="The copy change for HGVS duplications and deletions represented as Copy Number Change Variation.",
        ),
    ] = None,
    input_assembly: Annotated[
        Literal[ClinVarAssembly.GRCH37] | Literal[ClinVarAssembly.GRCH38] | None,
        Query(
            description="Assembly used for `q`. Only used when `q` is using genomic free text or gnomad vcf format",
        ),
    ] = None,
) -> NormalizeService:
    """Normalize and translate a HGVS, gnomAD VCF or Free Text description on GRCh37
    or GRCh38 assembly to a single VRS Variation. Performs fully-justified allele
    normalization. Will liftover to GRCh38 and aligns to a priority transcript. Will
    make inferences about the query.

    :param q: HGVS, gnomAD VCF or Free Text description on GRCh37 or GRCh38 assembly
    :param hgvs_dup_del_mode: This parameter determines how to interpret HGVS dup/del
        expressions in VRS.
    :param baseline_copies: Baseline copies for HGVS duplications and deletions.
        Required when `hgvs_dup_del_mode` is set to `copy_number_count`.
    :param copy_change: The copy change for HGVS duplications and deletions represented
        as Copy Number Change Variation. If not set, will use default `copy_change` for
        query.
    :param input_assembly: Assembly used for `q`. Only used when `q` is using genomic
        free text or gnomad vcf format
    :return: NormalizeService for variation
    """
    return await query_handler.normalize_handler.normalize(
        unquote(q),
        hgvs_dup_del_mode=hgvs_dup_del_mode,
        input_assembly=input_assembly,
        baseline_copies=baseline_copies,
        copy_change=copy_change,
    )


@app.get(
    "/variation/canonical_allele",
    summary="Describe a nucleotide sequence change as a Cat-VRS Canonical Allele",
    description=(
        "The service normalizes the supplied expression and uses the resulting "
        "VRS allele on a genomic or coding transcript reference sequence as the "
        "defining allele of the Canonical Allele. "
        "This endpoint uses the default HGVS duplication and deletion "
        "mode."
    ),
    response_model_exclude_none=True,
    tags=[Tag.MAIN],
)
async def canonical_allele(
    variation: Annotated[
        str,
        Query(
            description=(
                "Genomic or transcript HGVS, genomic free-text, or gnomAD VCF expression."
            ),
            pattern=r"\S",
            openapi_examples={
                "genomic": q_examples["hgvs_genomic"],
                "transcript": q_examples["hgvs_cdna"],
                "gnomad": q_examples["gnomad_vcf"],
            },
        ),
    ],
    input_assembly: Annotated[
        Literal[ClinVarAssembly.GRCH37, ClinVarAssembly.GRCH38] | None,
        Query(
            description=(
                "Assembly for genomic free text and gnomAD VCF. HGVS uses its accession."
            ),
        ),
    ] = None,
) -> CanonicalAlleleService:
    """Construct the category defined by the normalized nucleotide allele.

    :param variation: One nonblank genomic or transcript HGVS, genomic free-text,
        or gnomAD VCF expression.
    :param input_assembly: Assembly for genomic free text or gnomAD VCF.
        Accession-qualified HGVS identifies its own reference.
    :return: Normalizer metadata, warnings, and the Canonical Allele when eligible.
    """
    return await build_canonical_allele(
        variation, query_handler.normalize_handler, input_assembly
    )


@app.get(
    "/variation/protein_sequence_consequence",
    summary="Describe a protein sequence change as a Cat-VRS Protein Sequence Consequence",
    description=(
        "The service normalizes the supplied protein HGVS or free-text expression "
        "and uses the resulting VRS protein allele as the defining allele of the "
        "consequence. "
        "This endpoint uses the default HGVS duplication and deletion "
        "mode and does not accept an `hgvs_dup_del_mode` override."
    ),
    response_model_exclude_none=True,
    tags=[Tag.MAIN],
)
async def protein_sequence_consequence(
    variation: Annotated[
        str,
        Query(
            description="Protein HGVS or free-text expression.",
            pattern=r"\S",
            examples=["BRAF V600E"],
        ),
    ],
) -> ProteinSequenceConsequenceService:
    """Construct the category defined by the normalized protein allele.

    :param variation: Protein HGVS or free-text expression.
    :return: Normalizer metadata, warnings, and the consequence when eligible.
    """
    return await build_protein_sequence_consequence(
        variation, query_handler.normalize_handler
    )


@app.get(
    "/variation/translate_identifier",
    summary="Given an identifier, use SeqRepo to return a list of aliases.",
    response_description="A response to a validly-formed query.",
    response_model_exclude_none=True,
    description="Return list of aliases for an identifier",
    tags=[Tag.SEQREPO],
)
def translate_identifier(
    identifier: Annotated[
        str,
        Query(
            description="The identifier to find aliases for",
            openapi_examples={
                "refseq_transcript": {
                    "summary": "RefSeq transcript",
                    "value": "NM_004333.4",
                },
                "refseq_chromosome": {
                    "summary": "RefSeq chromosome",
                    "value": "NC_000007.14",
                },
                "grch38_chromosome": {
                    "summary": "GRCh38 chromosome",
                    "value": "GRCh38:7",
                },
            },
        ),
    ],
    target_namespaces: Annotated[
        str | None,
        Query(description="The namespaces of the aliases, separated by commas"),
    ] = None,
) -> TranslateIdentifierService:
    """Return data containing identifier aliases.

    :param str identifier: The identifier to find aliases for
    :param Optional[str] target_namespaces: The namespaces of the aliases,
        separated by commas
    :return: TranslateIdentifierService data
    """
    aliases = []
    warnings = []
    identifier = identifier.strip()
    try:
        aliases = query_handler.seqrepo_access.sr.translate_identifier(
            identifier, target_namespaces=target_namespaces
        )
    except KeyError:
        warnings = [f"Identifier, {identifier}, does not exist in SeqRepo"]
    except Exception as e:
        warnings = [f"SeqRepo could not translate identifier, {identifier}: {e}"]

    return TranslateIdentifierService(
        identifier_query=identifier,
        warnings=warnings,
        aliases=aliases,
        service_meta_=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
    )


from_fmt_descr = "Format of input variation to translate. Must be one of `beacon`, `gnomad`, `hgvs`, or `spdi`. If not provided, will assume the appropriate format."
require_validation_descr = "If `True` then validation checks must pass in order to return a VRS object. A `ValidationError` will be raised if validation checks fail. If `False` then VRS object will be returned even if validation checks fail. Defaults to `True`."
rle_seq_limit_descr = "If RLE is set as the new state after normalization, this sets the limit for the length of the `sequence`. To exclude `sequence` from the response, set to 0. For no limit, set to `None`."


@app.get(
    "/variation/translate_from",
    summary="Given variation as beacon, gnomad, hgvs or spdi representation, return VRS Allele object using VRS-Python's AlleleTranslator class",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="Return VRS Allele object",
    tags=[Tag.VRS_PYTHON],
)
def vrs_python_translate_from(
    variation: Annotated[
        str,
        Query(
            description="Variation to translate to VRS object. Must be represented as either beacon, gnomad, hgvs, or spdi.",
            openapi_examples={
                "hgvs": {
                    "summary": "HGVS",
                    "value": "NC_000007.14:g.140753336A>T",
                },
                "gnomad": {"summary": "gnomAD VCF", "value": "7-140753336-A-T"},
                "spdi": {"summary": "SPDI", "value": "NC_000007.14:140753335:A:T"},
                "beacon": {"summary": "Beacon", "value": "7 : 140753336 A > T"},
            },
        ),
    ],
    fmt: Annotated[
        TranslateFromFormat | None, Query(description=from_fmt_descr)
    ] = None,
    assembly_name: Annotated[
        str,
        Query(
            description="Assembly used for `variation`. Only used for beacon and gnomad.",
        ),
    ] = "GRCh38",
    require_validation: Annotated[
        bool, Query(description=require_validation_descr)
    ] = True,
    rle_seq_limit: Annotated[int | None, Query(description=rle_seq_limit_descr)] = 50,
) -> TranslateFromService:
    """Given variation query, return VRS Allele object.
    This endpoint exposes vrs-python AlleleTranslator's translate_from method

    :param variation: Variation to translate to VRS object. Must be represented as
        either beacon, gnomad, hgvs, or spdi.
    :param fmt: Format of input variation to translate. Must be one of `beacon`,
        `gnomad`, `hgvs`, or `spdi`. If not provided, will assume the appropriate format
    :param assembly_name: Assembly used for `variation`. Only used for beacon and gnomad
    :param require_validation: If `True` then validation checks must pass in order to
        return a VRS object. A `ValidationError` will be raised if validation checks
        fail. If `False` then VRS object will be returned even if validation checks
        fail. Defaults to `True`.
    :param rle_seq_limit: If RLE is set as the new state after normalization, this sets
        the limit for the length of the `sequence`. To exclude `sequence` from the
        response, set to 0. For no limit, set to `None`.
    :return: TranslateFromService containing VRS Allele object
    """
    variation_query = unquote(variation.strip())
    warnings = []
    vrs_variation = None
    try:
        resp = query_handler.vrs_python_tlr.translate_from(
            variation_query,
            fmt,
            assembly_name=assembly_name,
            require_validation=require_validation,
            rle_seq_limit=rle_seq_limit,
        )
    except (
        KeyError,
        ValueError,
        ValidationError,
        DataProxyValidationError,
    ) as e:
        warnings.append(f"vrs-python translator raised {type(e).__name__}: {e}")
    except HGVSError as e:
        warnings.append(f"hgvs raised {type(e).__name__}: {e}")
    except BioutilsError as e:
        warnings.append(f"bioutils raised {type(e).__name__}: {e}")
    else:
        vrs_variation = resp

    return TranslateFromService(
        query=TranslateFromQuery(variation=variation_query, fmt=fmt),
        warnings=warnings,
        variation=vrs_variation,
        service_meta_=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
        vrs_python_meta_=VrsPythonMeta(version=vrs_python_version),
    )


g_to_p_summary = (
    "Given GRCh38 gnomAD VCF, return VRS Variation object on MANE protein coordinate."
)
g_to_p_response_description = "A response to a validly-formed query."
g_to_p_description = (
    "Return VRS Variation object on protein coordinate for variation provided."
)
q_description = (
    "GRCh38 gnomAD VCF (chr-pos-ref-alt) to normalize to MANE protein variation."
)


@app.get(
    "/variation/gnomad_vcf_to_protein",
    summary=g_to_p_summary,
    response_model_exclude_none=True,
    response_description=g_to_p_response_description,
    description=g_to_p_description,
    tags=[Tag.TO_PROTEIN_VARIATION],
)
async def gnomad_vcf_to_protein(
    q: Annotated[
        str,
        Query(
            description=q_description,
            openapi_examples={
                "substitution": {
                    "summary": "Substitution",
                    "value": "7-140753336-A-T",
                },
                "deletion": {
                    "summary": "Deletion",
                    "value": "7-55174772-GGAATTAAGAGAAGC-G",
                },
                "insertion": {
                    "summary": "Insertion",
                    "value": "7-55181319-C-CGGGTTA",
                },
                "deletion_insertion": {
                    "summary": "Deletion-insertion",
                    "value": "7-55174776-TTAAGAGAAGCAACATCT-CAA",
                },
            },
        ),
    ],
    input_assembly: Annotated[
        Literal[ClinVarAssembly.GRCH37] | Literal[ClinVarAssembly.GRCH38] | None,
        Query(
            description="Assembly used for `q`.",
        ),
    ] = None,
) -> GnomadVcfToProteinService:
    """Return VRS representation for variation on protein coordinate.

    :param q: gnomad VCF to normalize to protein variation.
    :param input_assembly: Assembly used for `q`.
    :return: GnomadVcfToProteinService for variation
    """
    q = unquote(q.strip())
    return await query_handler.gnomad_vcf_to_protein_handler.gnomad_vcf_to_protein(
        q,
        input_assembly=input_assembly,
    )


hgvs_dup_del_mode_decsr = (
    "This parameter determines how to interpret HGVS dup/del expressions in VRS."
)
hgvs_dup_del_examples = {
    "duplication": {
        "summary": "Genomic duplication",
        "value": "NC_000003.12:g.49531262dup",
    },
    "ambiguous_duplication": {
        "summary": "Genomic ambiguous duplication",
        "value": "NC_000020.11:g.(?_30417576)_(31394018_?)dup",
    },
    "deletion": {
        "summary": "Genomic deletion",
        "value": "NC_000016.10:g.2087938_2087948del",
    },
    "ambiguous_deletion": {
        "summary": "Genomic ambiguous deletion",
        "value": "NC_000023.11:g.(31060227_31100351)_(33274278_33417151)del",
    },
}


def _get_allele(
    request_body: TranslateToQuery | TranslateToHGVSQuery, warnings: list
) -> models.Allele | None:
    """Return VRS allele object from request body. `warnings` will get updated if
    exceptions are raised

    :param Union[TranslateToQuery, TranslateToHGVSQuery] request_body: Request body
        containing `variation`
    :param List warnings: List of warnings
    :return: VRS Allele object if valid
    """
    allele = None
    try:
        allele = models.Allele(**request_body["variation"])
    except ValidationError as e:
        warnings.append(f"`allele` is not a valid VRS Allele: {e}")
    return allele


@app.post(
    "/variation/translate_to",
    summary="Given VRS Allele object as a dict, return variation expressed as "
    "queried format using vrs-python's translator class",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="Return variation in queried format representation. "
    "Request body must contain `variation` and `fmt`. `variation` is"
    " a VRS Allele object represented as a dict. `fmt` must be either"
    " `spdi` or `hgvs`",
    tags=[Tag.VRS_PYTHON],
)
async def vrs_python_translate_to(request_body: TranslateToQuery) -> TranslateToService:
    """Given VRS Allele object as a dict, return variation expressed as queried
    format using vrs-python's translator class

    :param TranslateToQuery request_body: Request body. `variation` is a VRS Allele
        object represented as a dict. `fmt` must be either `spdi` or `hgvs`
    :return: TranslateToService containing variation represented as fmt representation
        if valid VRS Allele, and warnings if found
    """
    query = request_body
    request_body = request_body.model_dump(by_alias=True)
    warnings = []

    allele = _get_allele(request_body, warnings)

    variations = []
    if allele:
        try:
            variations = query_handler.vrs_python_tlr.translate_to(
                allele, request_body["fmt"]
            )
        except ValueError as e:
            warnings.append(f"vrs-python translator raised {type(e).__name__}: {e}")

    return TranslateToService(
        query=query,
        warnings=warnings,
        variations=variations,
        service_meta_=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
        vrs_python_meta_=VrsPythonMeta(version=vrs_python_version),
    )


to_hgvs_descr = (
    "Return variation as HGVS expressions. Request body must"
    " contain `variation`, a VRS Allele object represented as a dict. "
    "Can include optional parameter `namespace`. If `namespace` is not"
    " None, returns HGVS strings for the specified namespace. If "
    "`namespace` is None, returns HGVS strings for all alias translations."
)


@app.post(
    "/variation/vrs_allele_to_hgvs",
    summary="Given VRS Allele object as a dict, return HGVS expression(s)",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description=to_hgvs_descr,
    tags=[Tag.VRS_PYTHON],
)
async def vrs_python_to_hgvs(request_body: TranslateToHGVSQuery) -> TranslateToService:
    """Given VRS Allele object as a dict, return variation expressed as HGVS
        expression(s)

    :param TranslateToHGVSQuery request_body: Request body. `variation` is a VRS Allele
        object represented as a dict. Can provide optional parameter `namespace`.
        If `namespace` is not None, returns HGVS strings for the specified namespace.
        If `namespace` is None, returns HGVS strings for all alias translations.
    :return: TranslateToService containing variation represented as HGVS representation
        if valid VRS Allele, and warnings if found
    """
    query = request_body
    request_body = request_body.model_dump(by_alias=True)
    warnings = []

    allele = _get_allele(request_body, warnings)

    variations = []
    if allele:
        try:
            variations = query_handler.vrs_python_tlr._to_hgvs(  # noqa: SLF001
                allele, namespace=request_body.get("namespace") or "refseq"
            )
        except ValueError as e:
            warnings.append(f"vrs-python translator raised {type(e).__name__}: {e}")

    return TranslateToService(
        query=query,
        warnings=warnings,
        variations=variations,
        service_meta_=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
        vrs_python_meta_=VrsPythonMeta(version=vrs_python_version),
    )


@app.get(
    "/variation/hgvs_to_copy_number_count",
    summary="Given HGVS expression, return VRS Copy Number Count Variation",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="Return VRS Copy Number Count Variation",
    tags=[Tag.TO_COPY_NUMBER_VARIATION],
)
async def hgvs_to_copy_number_count(
    hgvs_expr: Annotated[
        str,
        Query(description="Variation query", openapi_examples=hgvs_dup_del_examples),
    ],
    baseline_copies: Annotated[
        int | None,
        Query(
            description="Baseline copies for duplication",
            openapi_examples={"diploid": {"summary": "Diploid", "value": 2}},
        ),
    ],
    do_liftover: Annotated[
        bool, Query(description="Whether or not to liftover to GRCh38 assembly.")
    ] = False,
) -> HgvsToCopyNumberCountService:
    """Given hgvs expression, return copy number count variation

    :param hgvs_expr: HGVS expression
    :param baseline_copies: Baseline copies number
    :param do_liftover: Whether or not to liftover to GRCh38 assembly
    :return: HgvsToCopyNumberCountService
    """
    return await query_handler.to_copy_number_handler.hgvs_to_copy_number_count(
        unquote(hgvs_expr.strip()),
        baseline_copies,
        do_liftover,
    )


@app.get(
    "/variation/hgvs_to_copy_number_change",
    summary="Given HGVS expression, return VRS Copy Number Change Variation",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="Return VRS Copy Number Change Variation",
    tags=[Tag.TO_COPY_NUMBER_VARIATION],
)
async def hgvs_to_copy_number_change(
    hgvs_expr: Annotated[
        str,
        Query(description="Variation query", openapi_examples=hgvs_dup_del_examples),
    ],
    copy_change: Annotated[models.CopyChange, Query(description="The copy change")],
    do_liftover: Annotated[
        bool, Query(description="Whether or not to liftover to GRCh38 assembly.")
    ] = False,
) -> HgvsToCopyNumberChangeService:
    """Given hgvs expression, return copy number change variation

    :param hgvs_expr: HGVS expression
    :param copy_change: copy change
    :param do_liftover: Whether or not to liftover to GRCh38 assembly
    :return: HgvsToCopyNumberChangeService
    """
    return await query_handler.to_copy_number_handler.hgvs_to_copy_number_change(
        unquote(hgvs_expr.strip()),
        copy_change,
        do_liftover,
    )


@app.post(
    "/variation/parsed_to_cn_var",
    summary="Given parsed genomic components, return VRS Copy Number Count Variation",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="Return VRS Copy Number Count Variation",
    tags=[Tag.TO_COPY_NUMBER_VARIATION],
)
def parsed_to_cn_var(request_body: ParsedToCnVarQuery) -> ParsedToCnVarService:
    """Given parsed genomic components, return Copy Number Count Variation.

    :param request_body: Request body
    :return: ParsedToCnVarService containing Copy Number Count variation and list of
        warnings
    """
    try:
        return query_handler.to_copy_number_handler.parsed_to_copy_number(request_body)
    except Exception:
        traceback_resp = traceback.format_exc().splitlines()
        _logger.exception(traceback_resp)

        return ParsedToCnVarService(
            copy_number_count=None,
            warnings=["Unhandled exception. See logs for more details."],
            service_meta_=ServiceMeta(
                version=__version__,
                response_datetime=datetime.datetime.now(tz=datetime.UTC),
            ),
        )


@app.post(
    "/variation/parsed_to_cx_var",
    summary="Given parsed genomic components, return VRS Copy Number Change Variation",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="Return VRS Copy Number Change Variation",
    tags=[Tag.TO_COPY_NUMBER_VARIATION],
)
def parsed_to_cx_var(request_body: ParsedToCxVarQuery) -> ParsedToCxVarService:
    """Given parsed genomic components, return Copy Number Change Variation

    :param request_body: Request body
    :return: ParsedToCxVarService containing Copy Number Change variation and list of
        warnings
    """
    try:
        return query_handler.to_copy_number_handler.parsed_to_copy_number(request_body)
    except Exception:
        traceback_resp = traceback.format_exc().splitlines()
        _logger.exception(traceback_resp)

        return ParsedToCxVarService(
            copy_number_count=None,
            warnings=["Unhandled exception. See logs for more details."],
            service_meta_=ServiceMeta(
                version=__version__,
                response_datetime=datetime.datetime.now(tz=datetime.UTC),
            ),
        )


amplification_to_cx_var_descr = (
    "Translate amplification to VRS Copy Number Change "
    "Variation. If `sequence`, `start`, and `end` are "
    "all provided, will return a SequenceLocation with "
    "those properties. Else, gene-normalizer will be "
    "used to retrieve the SequenceLocation."
)


@app.get(
    "/variation/amplification_to_cx_var",
    summary="Given amplification query, return VRS Copy Number Change Variation",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description=amplification_to_cx_var_descr,
    tags=[Tag.TO_COPY_NUMBER_VARIATION],
)
def amplification_to_cx_var(
    gene: Annotated[
        str,
        Query(
            description="Gene query",
            openapi_examples={
                "braf": {"summary": "BRAF", "value": "BRAF"},
                "kit": {"summary": "KIT", "value": "KIT"},
            },
        ),
    ],
    sequence_id: Annotated[str | None, Query(description="Sequence identifier")] = None,
    start: Annotated[
        int | None, Query(description="Start position as residue coordinate")
    ] = None,
    end: Annotated[
        int | None, Query(description="End position as residue coordinate")
    ] = None,
) -> AmplificationToCxVarService:
    """Given amplification query, return Copy Number Change Variation
    Parameter priority:
        1. sequence, start, end (must provide ALL)
        2. use the gene-normalizer to get the SequenceLocation

    :param gene: Gene query
    :param sequence_id: Sequence ID for the location. If set, must also provide `start`
        and `end`
    :param start: Start position as residue coordinate for the sequence location.
        If set, must also provide `sequence` and `end`
    :param end: End position as residue coordinate for the sequence location. If set,
        must also provide `sequence` and `start`
    :return: AmplificationToCxVarService containing Copy Number Change and
        list of warnings
    """
    return query_handler.to_copy_number_handler.amplification_to_cx_var(
        gene=gene,
        sequence_id=sequence_id,
        start=start,
        end=end,
    )


p_ac_examples = {"braf": {"summary": "BRAF (NP_004324.2)", "value": "NP_004324.2"}}
p_pos_examples = {"braf_v600": {"summary": "BRAF V600", "value": 600}}


@app.get(
    "/variation/alignment_mapper/p_to_c",
    summary="Translate protein representation to cDNA representation",
    response_description="A response to a validly-formed query.",
    description="Given protein accession and positions, return associated cDNA "
    "accession and positions to codon(s)",
    response_model_exclude_none=True,
    tags=[Tag.ALIGNMENT_MAPPER],
)
async def p_to_c(
    p_ac: Annotated[
        str,
        Query(description="Protein RefSeq accession", openapi_examples=p_ac_examples),
    ],
    p_start_pos: Annotated[
        int,
        Query(description="Protein start position", openapi_examples=p_pos_examples),
    ],
    p_end_pos: Annotated[
        int,
        Query(description="Protein end position", openapi_examples=p_pos_examples),
    ],
    coordinate_type: Annotated[
        CoordinateType,
        Query(
            description="Coordinate type for `p_start_pos` and `p_end_pos`",
        ),
    ] = CoordinateType.RESIDUE,
) -> ToCdnaService:
    """Translate protein representation to cDNA representation

    :param str p_ac: Protein RefSeq accession
    :param int p_start_pos: Protein start position
    :param int p_end_pos: Protein end position
    :param CoordinateType coordinate_type: Coordinate type for `p_start_pos` and `p_end_pos`.
    :return: ToCdnaService containing cDNA representation, warnings, and
        service meta
    """
    try:
        c_data, w = await query_handler.alignment_mapper.p_to_c(
            p_ac, p_start_pos, p_end_pos, coordinate_type
        )
    except Exception:
        _logger.exception("Unhandled exception: %s")
        w = "Unhandled exception. See logs for more information."
        c_data = None
    return ToCdnaService(
        c_data=c_data,
        warnings=[w] if w else [],
        service_meta=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
    )


@app.get(
    "/variation/alignment_mapper/c_to_g",
    summary="Translate cDNA representation to genomic representation",
    response_description="A response to a validly-formed query.",
    description="Given cDNA accession and positions for codon(s), return associated genomic"
    " accession and positions for a given target genome assembly",
    response_model_exclude_none=True,
    tags=[Tag.ALIGNMENT_MAPPER],
)
async def c_to_g(
    c_ac: Annotated[
        str,
        Query(
            description="cDNA RefSeq accession",
            openapi_examples={
                "braf": {"summary": "BRAF (NM_004333.6)", "value": "NM_004333.6"}
            },
        ),
    ],
    c_start_pos: Annotated[
        int,
        Query(
            description="cDNA start position for codon",
            openapi_examples={
                "braf_v600": {"summary": "BRAF V600 codon start", "value": 1798}
            },
        ),
    ],
    c_end_pos: Annotated[
        int,
        Query(
            description="cDNA end position for codon",
            openapi_examples={
                "braf_v600": {"summary": "BRAF V600 codon end", "value": 1800}
            },
        ),
    ],
    cds_start: Annotated[
        int | None,
        Query(description="CDS start site. If not provided, this will be computed."),
    ] = None,
    coordinate_type: Annotated[
        CoordinateType,
        Query(
            description="Coordinate type for `c_start_pos` and `c_end_pos`",
        ),
    ] = CoordinateType.RESIDUE,
    target_genome_assembly: Annotated[
        Assembly, Query(description="Genomic assembly to map to")
    ] = Assembly.GRCH38,
) -> ToGenomicService:
    """Translate cDNA representation to genomic representation

    :param str c_ac: cDNA RefSeq accession
    :param int c_start_pos: cDNA start position for codon
    :param int c_end_pos: cDNA end position for codon
    :param Optional[int] cds_start: CDS start site. If not provided, this will be
        computed.
    :param CoordinateType coordinate_type: Coordinate type for `c_start_pos` and `c_end_pos`.
    :param Assembly target_genome_assembly: Genome assembly to get genomic data for
    :return: ToGenomicService containing genomic representation, warnings, and
        service meta
    """
    try:
        g_data, w = await query_handler.alignment_mapper.c_to_g(
            c_ac,
            c_start_pos,
            c_end_pos,
            cds_start=cds_start,
            coordinate_type=coordinate_type,
            target_genome_assembly=target_genome_assembly,
        )
    except Exception:
        _logger.exception("Unhandled exception")
        w = "Unhandled exception. See logs for more information."
        g_data = None
    return ToGenomicService(
        g_data=g_data,
        warnings=[w] if w else [],
        service_meta=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
    )


@app.get(
    "/variation/alignment_mapper/p_to_g",
    summary="Translate protein representation to genomic representation",
    response_description="A response to a validly-formed query.",
    description="Given protein accession and positions, return associated genomic "
    "accession and positions for a given target genome assembly",
    response_model_exclude_none=True,
    tags=[Tag.ALIGNMENT_MAPPER],
)
async def p_to_g(
    p_ac: Annotated[
        str,
        Query(description="Protein RefSeq accession", openapi_examples=p_ac_examples),
    ],
    p_start_pos: Annotated[
        int,
        Query(description="Protein start position", openapi_examples=p_pos_examples),
    ],
    p_end_pos: Annotated[
        int,
        Query(description="Protein end position", openapi_examples=p_pos_examples),
    ],
    coordinate_type: Annotated[
        CoordinateType,
        Query(
            description="Coordinate type for `p_start_pos` and `p_end_pos`",
        ),
    ] = CoordinateType.RESIDUE,
    target_genome_assembly: Annotated[
        Assembly, Query(description="Genomic assembly to map to")
    ] = Assembly.GRCH38,
) -> ToGenomicService:
    """Translate protein representation to genomic representation

    :param str p_ac: Protein RefSeq accession
    :param int p_start_pos: Protein start position
    :param int p_end_pos: Protein end position
    :param CoordinateType coordinate_type: Coordinate type for `p_start_pos` and `p_end_pos`.
    :param Assembly target_genome_assembly: Genome assembly to get genomic data for
    :return: ToGenomicService containing genomic representation, warnings, and
        service meta
    """
    try:
        g_data, w = await query_handler.alignment_mapper.p_to_g(
            p_ac,
            p_start_pos,
            p_end_pos,
            coordinate_type=coordinate_type,
            target_genome_assembly=target_genome_assembly,
        )
    except Exception:
        _logger.exception("Unhandled exception")
        w = "Unhandled exception. See logs for more information."
        g_data = None
    return ToGenomicService(
        g_data=g_data,
        warnings=[w] if w else [],
        service_meta=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
    )


@app.get(
    "/variation/feature_overlap",
    summary="Given GRCh38 genomic data, find the overlapping MANE features (gene and cds)",
    response_model_exclude_none=True,
    response_description="A response to a validly-formed query.",
    description="The genomic data is specified as a sequence location by `chromosome`, `start`, `end`. All CDS regions with which the input sequence location has nonzero base pair overlap will be returned.",
    tags=[Tag.FEATURE_OVERLAP],
)
def get_feature_overlap(
    start: Annotated[
        int,
        Query(
            description="GRCh38 start position",
            openapi_examples={"braf": {"summary": "BRAF CDS", "value": 140726494}},
        ),
    ] = ...,
    end: Annotated[
        int,
        Query(
            description="GRCh38 end position",
            openapi_examples={"braf": {"summary": "BRAF CDS", "value": 140726516}},
        ),
    ] = ...,
    chromosome: Annotated[
        str | None,
        Query(
            description="Chromosome. 1..22, X, or Y. If not provided, must provide `identifier`. If both `chromosome` and `identifier` are provided, `chromosome` will be used.",
            openapi_examples={"chr7": {"summary": "Chromosome 7", "value": "7"}},
        ),
    ] = None,
    identifier: Annotated[
        str | None,
        Query(
            description="Genomic identifier on GRCh38 assembly. If not provided, must provide `chromosome`. If both `chromosome` and `identifier` are provided, `chromosome` will be used."
        ),
    ] = None,
    coordinate_type: Annotated[
        CoordinateType, Query(description="Coordinate type for `start` and `end`")
    ] = CoordinateType.RESIDUE,
) -> FeatureOverlapService:
    """Given GRCh38 genomic data, find the overlapping MANE features (gene and cds)
    The genomic data is specified as a sequence location by `chromosome`, `start`,
    `end`. All CDS regions with which the input sequence location has nonzero base
    pair overlap will be returned.

    :param start: GRCh38 start position
    :param end: GRCh38 end position
    :param chromosome: Chromosome. 1..22, X, or Y. If not provided, must provide
        `identifier`. If both `chromosome` and `identifier` are provided,
        `chromosome` will be used.
    :param identifier: Genomic identifier on GRCh38 assembly. If not provided, must
        provide `chromosome`. If both `chromosome` and `identifier` are provided,
        `chromosome` will be used.
    :param coordinate_type: Residue mode for `start` and `end`
    :return: MANE feature (gene/cds) overlap data represented as a dict. The
        dictionary will be keyed by genes which overlap the input sequence location.
        Each gene contains a list of the overlapping CDS regions with the beginning
        and end of the input sequence location's overlap with each
    """
    try:
        overlap_data = feature_overlap.get_grch38_mane_gene_cds_overlap(
            start=start,
            end=end,
            chromosome=chromosome,
            identifier=identifier,
            coordinate_type=coordinate_type,
        )
        errors = []
    except FeatureOverlapError as e:
        errors = [str(e)]
        overlap_data = None

    return FeatureOverlapService(
        feature_overlap=overlap_data,
        warnings=errors,
        service_meta=ServiceMeta(
            version=__version__,
            response_datetime=datetime.datetime.now(tz=datetime.UTC),
        ),
    )
