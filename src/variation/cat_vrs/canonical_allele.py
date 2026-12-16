"""Build Cat-VRS Canonical Alleles from normalized nucleotide alleles."""

from typing import Literal

from ga4gh.cat_vrs.models import Constraint, DefiningAlleleConstraint, Relation
from ga4gh.cat_vrs.recipes import CanonicalAllele, SystemUri
from ga4gh.core.models import Coding, MappableConcept, code
from ga4gh.vrs import models
from pydantic import BaseModel, ConfigDict

from variation import __version__
from variation.normalize import Normalize
from variation.schemas.normalize_response_schema import ServiceMeta
from variation.schemas.service_schema import ClinVarAssembly

_RELATION_CODES = (
    (Relation.LIFTOVER_TO, SystemUri.GKS_ALLELE_RELATION),
    (Relation.TRANSCRIBED_TO, SystemUri.SEQUENCE_ONTOLOGY),
)


class CanonicalAlleleService(BaseModel):
    """Return warnings and service metadata even when no allele qualifies."""

    canonical_allele: CanonicalAllele | None = None
    warnings: list[str]
    service_meta_: ServiceMeta

    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "canonical_allele": {
                    "type": "CategoricalVariant",
                    "name": "NM_004958.4:c.5992_5993del",
                    "constraints": [
                        {
                            "type": "DefiningAlleleConstraint",
                            "allele": {
                                "type": "Allele",
                                "id": "ga4gh:VA.0TMQdMT2OBisJ9FI4tkzaBtxGB7r8FfJ",
                                "digest": "0TMQdMT2OBisJ9FI4tkzaBtxGB7r8FfJ",
                                "location": {
                                    "type": "SequenceLocation",
                                    "id": "ga4gh:SL.gLe4d4Seuxn5fLCfO_2g34gF86vpGvo1",
                                    "digest": "gLe4d4Seuxn5fLCfO_2g34gF86vpGvo1",
                                    "start": 6112,
                                    "end": 6114,
                                    "sequence": "AT",
                                    "sequenceReference": {
                                        "type": "SequenceReference",
                                        "refgetAccession": "SQ.QheGYEnKbwNpM3LulbPTBQhyBSyZwuYm",
                                        "moleculeType": "mRNA",
                                        "residueAlphabet": "na",
                                    },
                                },
                                "state": {
                                    "type": "ReferenceLengthExpression",
                                    "length": 0,
                                    "repeatSubunitLength": 2,
                                    "sequence": "",
                                },
                            },
                            "relations": [
                                {
                                    "primaryCoding": {
                                        "code": relation.value,
                                        "system": system.value,
                                    }
                                }
                                for relation, system in _RELATION_CODES
                            ],
                        }
                    ],
                },
                "warnings": [],
                "service_meta_": {
                    "name": "variation-normalizer",
                    "version": __version__,
                    "response_datetime": "2026-01-01T00:00:00Z",
                    "url": "https://github.com/cancervariants/variation-normalization",
                },
            }
        }
    )


async def build_canonical_allele(
    variation: str,
    normalizer: Normalize,
    input_assembly: Literal[ClinVarAssembly.GRCH37, ClinVarAssembly.GRCH38]
    | None = None,
) -> CanonicalAlleleService:
    """Build a Canonical Allele from a genomic or coding transcript allele.

    Use the trimmed expression as the name and the allele selected by
    ``normalize()`` as the defining allele. Preserve normalization warnings.

    :param variation: Genomic or transcript HGVS, genomic free-text, or gnomAD
        VCF expression.
    :param normalizer: Configured variation normalizer.
    :param input_assembly: Assembly for genomic free text and gnomAD VCF.
        If omitted, the normalizer selects the assembly.
    :return: Service metadata, warnings, and the Canonical Allele when the
        defining allele has a genomic or mRNA reference and a nucleotide alphabet.
    """
    expression = variation.strip()
    normalized = await normalizer.normalize(
        expression, input_assembly=input_assembly, annotate_sequence_reference=True
    )
    response = CanonicalAlleleService(
        warnings=normalized.warnings, service_meta_=normalized.service_meta_
    )

    allele = normalized.variation
    if allele is None:
        response.warnings.append(
            "Normalization did not produce a nucleotide defining allele."
        )
        return response

    if not isinstance(allele, models.Allele):
        response.warnings.append(
            f"A Canonical Allele requires a nucleotide Allele. Normalization returned {allele.type}."
        )
        return response

    reference = (
        allele.location.sequenceReference
        if isinstance(allele.location, models.SequenceLocation)
        else None
    )
    if not (
        isinstance(reference, models.SequenceReference)
        and reference.moleculeType
        in {models.MoleculeType.GENOMIC, models.MoleculeType.MRNA}
        and reference.residueAlphabet == models.ResidueAlphabet.NA
    ):
        response.warnings.append(
            "A Canonical Allele requires a nucleotide change on a genomic or coding transcript reference sequence."
        )
        return response

    response.canonical_allele = CanonicalAllele(
        name=expression,
        constraints=[
            Constraint(
                root=DefiningAlleleConstraint(
                    allele=allele,
                    relations=[
                        MappableConcept(
                            primaryCoding=Coding(
                                code=code(root=relation.value), system=system.value
                            )
                        )
                        for relation, system in _RELATION_CODES
                    ],
                )
            )
        ],
    )
    return response
