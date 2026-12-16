"""Tests for protein sequence consequences and their HTTP representation."""

import pytest
from fastapi.testclient import TestClient
from ga4gh.vrs import models
from httpx2 import ASGITransport, AsyncClient

from variation.cat_vrs.protein_sequence_consequence import (
    build_protein_sequence_consequence,
)
from variation.main import app
from variation.query import QueryHandler

PATH = "/variation/protein_sequence_consequence"


async def test_equivalent_protein_expressions(test_query_handler: QueryHandler) -> None:
    """Resolve HGVS and free text to the same defining protein allele."""
    normalizer = test_query_handler.normalize_handler
    normalization_result = await normalizer.normalize("BRAF V600E")
    vrs_variation = normalization_result.variation
    assert isinstance(vrs_variation, models.Allele)
    assert isinstance(vrs_variation.location, models.SequenceLocation)

    sequence_reference = vrs_variation.location.sequenceReference
    assert isinstance(sequence_reference, models.SequenceReference)
    assert sequence_reference.moleculeType == models.MoleculeType.PROTEIN
    assert sequence_reference.residueAlphabet is None

    expected_allele = vrs_variation.model_dump(mode="json", exclude_none=True)
    expected_allele["location"]["sequenceReference"].update(
        moleculeType="protein", residueAlphabet="aa"
    )

    for expression in ("BRAF V600E", "NP_004324.2:p.Val600Glu"):
        response = await build_protein_sequence_consequence(expression, normalizer)

        consequence = response.protein_sequence_consequence
        assert consequence is not None
        (constraint,) = consequence.constraints
        assert (
            constraint.model_dump(mode="json", exclude_none=True)["allele"]
            == expected_allele
        )


@pytest.mark.parametrize("expression", [None, "", " \t "])
def test_required_expression(expression: str | None) -> None:
    """Reject missing and blank expressions during request validation."""
    params = {} if expression is None else {"variation": expression}

    response = TestClient(app).get(PATH, params=params)

    assert response.status_code == 422
    assert response.json()["detail"][0]["loc"] == ["query", "variation"]


async def test_protein_sequence_consequence_endpoint(braf_v600e: models.Allele) -> None:
    """Serialize the defining protein allele and omit members."""
    expression = "BRAF V600E"
    expected_allele = braf_v600e.model_dump(mode="json", exclude_none=True)
    expected_allele["location"]["sequenceReference"].update(
        moleculeType="protein", residueAlphabet="aa"
    )

    async with AsyncClient(
        transport=ASGITransport(app=app), base_url="http://test"
    ) as client:
        response = await client.get(PATH, params={"variation": f"  {expression}  "})

    assert response.status_code == 200
    body = response.json()
    assert body["warnings"] == []
    assert body["protein_sequence_consequence"] == {
        "type": "CategoricalVariant",
        "name": expression,
        "constraints": [
            {
                "type": "DefiningAlleleConstraint",
                "allele": expected_allele,
                "relations": [
                    {
                        "primaryCoding": {
                            "code": "translation_of",
                            "system": "http://www.sequenceontology.org",
                        }
                    }
                ],
            }
        ],
    }


@pytest.mark.parametrize(
    "expression",
    [
        pytest.param("NM_004333.4:c.1799T>A", id="cdna"),
        pytest.param("NC_000007.13:g.140453136A>T", id="genomic"),
    ],
)
async def test_rejects_nucleotide_expression(
    expression: str, test_query_handler: QueryHandler
) -> None:
    """Reject normalized cDNA and genomic alleles with a nucleotide warning."""
    response = await build_protein_sequence_consequence(
        expression, test_query_handler.normalize_handler
    )

    assert response.protein_sequence_consequence is None
    assert (
        "The normalized variation is on a nucleotide sequence. "
        "A Protein Sequence Consequence requires a protein allele."
    ) in response.warnings


async def test_rejects_amplification(test_query_handler: QueryHandler) -> None:
    """Explain why a copy number change cannot define a protein consequence."""
    response = await build_protein_sequence_consequence(
        "BRAF Amplification", test_query_handler.normalize_handler
    )

    assert response.protein_sequence_consequence is None
    assert (
        "A Protein Sequence Consequence requires an Allele. "
        "Normalization returned CopyNumberChange."
    ) in response.warnings


async def test_preserves_normalization_warnings(
    test_query_handler: QueryHandler,
) -> None:
    """Preserve normalization warnings when the reference residue is incorrect."""
    expression = "NP_004324.2:p.Glu600Val"
    normalizer = test_query_handler.normalize_handler
    normalization_result = await normalizer.normalize(expression)
    assert normalization_result.variation is None
    assert normalization_result.warnings

    response = await build_protein_sequence_consequence(expression, normalizer)

    assert response.protein_sequence_consequence is None
    assert response.warnings == normalization_result.warnings
