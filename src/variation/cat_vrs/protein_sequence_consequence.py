"""Normalize protein variation expressions and construct protein sequence consequences."""

from ga4gh.cat_vrs.models import Constraint, DefiningAlleleConstraint, Relation
from ga4gh.cat_vrs.recipes import ProteinSequenceConsequence, SystemUri
from ga4gh.core.models import MappableConcept
from ga4gh.vrs import models
from pydantic import BaseModel, ConfigDict
from pydantic.config import JsonDict

from variation import __version__
from variation.normalize import Normalize
from variation.schemas.normalize_response_schema import ServiceMeta

TRANSLATION_OF: JsonDict = {
    "primaryCoding": {
        "code": Relation.TRANSLATION_OF.value,
        "system": SystemUri.SEQUENCE_ONTOLOGY.value,
    }
}


class ProteinSequenceConsequenceService(BaseModel):
    """Protein consequence defined by a normalized protein allele."""

    protein_sequence_consequence: ProteinSequenceConsequence | None = None
    warnings: list[str]
    service_meta_: ServiceMeta

    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "protein_sequence_consequence": {
                    "type": "CategoricalVariant",
                    "name": "BRAF V600E",
                    "constraints": [
                        {
                            "type": "DefiningAlleleConstraint",
                            "allele": {
                                "id": "ga4gh:VA.j4XnsLZcdzDIYa5pvvXM7t1wn9OITr0L",
                                "digest": "j4XnsLZcdzDIYa5pvvXM7t1wn9OITr0L",
                                "location": {
                                    "id": "ga4gh:SL.t-3DrWALhgLdXHsupI-e-M00aL3HgK3y",
                                    "digest": "t-3DrWALhgLdXHsupI-e-M00aL3HgK3y",
                                    "end": 600,
                                    "start": 599,
                                    "sequenceReference": {
                                        "type": "SequenceReference",
                                        "moleculeType": "protein",
                                        "residueAlphabet": "aa",
                                        "refgetAccession": "SQ.cQvw4UsHHRRlogxbWCB8W-mKD4AraM9y",
                                    },
                                    "type": "SequenceLocation",
                                    "sequence": "V",
                                },
                                "state": {
                                    "sequence": "E",
                                    "type": "LiteralSequenceExpression",
                                },
                                "type": "Allele",
                            },
                            "relations": [TRANSLATION_OF],
                        }
                    ],
                },
                "warnings": [],
                "service_meta_": {
                    "name": "variation-normalizer",
                    "version": __version__,
                    "response_datetime": "2022-01-26T22:23:41.821673",
                    "url": "https://github.com/cancervariants/variation-normalization",
                },
            }
        }
    )


async def build_protein_sequence_consequence(
    variation: str, normalizer: Normalize
) -> ProteinSequenceConsequenceService:
    """Build a Protein Sequence Consequence from a protein expression.

    The builder leaves ``hgvs_dup_del_mode`` at the normalizer's default.
    Only protein alleles can define a Protein Sequence Consequence.

    :param variation: Protein HGVS or free-text expression.
    :param normalizer: Configured variation normalizer.
    :return: Protein Sequence Consequence response with warnings explaining
        why a variation is ineligible, if applicable.
    """
    expression = variation.strip()
    normalization_result = await normalizer.normalize(
        expression, annotate_sequence_reference=True
    )

    response = ProteinSequenceConsequenceService(
        service_meta_=normalization_result.service_meta_,
        warnings=normalization_result.warnings,
    )
    vrs_variation = normalization_result.variation
    if vrs_variation is None:
        return response

    if not isinstance(vrs_variation, models.Allele):
        response.warnings.append(
            "A Protein Sequence Consequence requires an Allele. "
            f"Normalization returned {vrs_variation.type}."
        )
        return response

    sequence_reference = (
        vrs_variation.location.sequenceReference
        if isinstance(vrs_variation.location, models.SequenceLocation)
        else None
    )
    if (
        isinstance(sequence_reference, models.SequenceReference)
        and sequence_reference.residueAlphabet == models.ResidueAlphabet.NA
    ):
        response.warnings.append(
            "The normalized variation is on a nucleotide sequence. "
            "A Protein Sequence Consequence requires a protein allele."
        )
    elif (
        isinstance(sequence_reference, models.SequenceReference)
        and sequence_reference.moleculeType == models.MoleculeType.PROTEIN
    ):
        response.protein_sequence_consequence = ProteinSequenceConsequence(
            name=expression,
            constraints=[
                Constraint(
                    root=DefiningAlleleConstraint(
                        allele=vrs_variation,
                        relations=[MappableConcept.model_validate(TRANSLATION_OF)],
                    )
                )
            ],
        )
    else:
        response.warnings.append(
            "Unable to establish that the normalized allele is on a protein reference sequence."
        )

    return response
