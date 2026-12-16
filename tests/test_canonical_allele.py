"""Tests for Canonical Alleles and their HTTP representation."""

from typing import Literal

import pytest
from fastapi.testclient import TestClient
from ga4gh.cat_vrs.recipes import CanonicalAllele
from ga4gh.vrs import models
from httpx2 import ASGITransport, AsyncClient

from variation.cat_vrs.canonical_allele import build_canonical_allele
from variation.main import app
from variation.query import QueryHandler
from variation.schemas.service_schema import ClinVarAssembly

PATH = "/variation/canonical_allele"


@pytest.mark.parametrize(
    ("expression", "assembly", "molecule_type"),
    [
        ("NC_000007.14:g.140753336A>T", None, "genomic"),
        ("7-140453136-A-T", ClinVarAssembly.GRCH37, "genomic"),
        ("7-140753336-A-T", ClinVarAssembly.GRCH38, "genomic"),
        ("NM_004333.4:c.1799T>A", None, "mRNA"),
    ],
)
async def test_defining_allele(
    test_query_handler: QueryHandler,
    expression: str,
    assembly: Literal[ClinVarAssembly.GRCH37, ClinVarAssembly.GRCH38] | None,
    molecule_type: str,
) -> None:
    """Preserve the normalized allele and annotate its nucleotide reference."""
    normalizer = test_query_handler.normalize_handler
    normalized = await normalizer.normalize(expression, input_assembly=assembly)
    assert isinstance(normalized.variation, models.Allele)

    expected = normalized.variation.model_dump(mode="json", exclude_none=True)
    expected["location"]["sequenceReference"].update(
        moleculeType=molecule_type, residueAlphabet="na"
    )

    response = await build_canonical_allele(
        expression, normalizer, input_assembly=assembly
    )

    assert response.canonical_allele is not None
    (constraint,) = response.canonical_allele.constraints
    assert constraint.model_dump(mode="json", exclude_none=True)["allele"] == expected
    assert response.warnings == normalized.warnings


async def test_distinct_genomic_changes(test_query_handler: QueryHandler) -> None:
    """Keep distinct allele IDs for two genomic edits that produce BRAF V600E."""
    normalizer = test_query_handler.normalize_handler
    # BRAF is on the reverse strand. These edits change GTG to GAG and GAA.
    ids = set()
    for expression in (
        "NC_000007.14:g.140753336A>T",
        "NC_000007.14:g.140753335_140753336delinsTT",
    ):
        response = await build_canonical_allele(expression, normalizer)
        assert response.canonical_allele is not None
        (constraint,) = response.canonical_allele.constraints
        allele = constraint.model_dump(exclude_none=True)["allele"]
        ids.add(allele["id"])

    assert len(ids) == 2


@pytest.mark.parametrize(
    ("expression", "expected_warning"),
    [
        pytest.param(
            "BRAF V600E",
            "A Canonical Allele requires a nucleotide change on a genomic or "
            "coding transcript reference sequence.",
            id="protein",
        ),
        pytest.param(
            "BRAF amplification",
            "A Canonical Allele requires a nucleotide Allele. "
            "Normalization returned CopyNumberChange.",
            id="copy-number-change",
        ),
    ],
)
async def test_ineligible_variation(
    expression: str, expected_warning: str, test_query_handler: QueryHandler
) -> None:
    """Explain why protein and copy number variations cannot define a Canonical Allele."""
    response = await build_canonical_allele(
        expression, test_query_handler.normalize_handler
    )

    assert response.canonical_allele is None
    assert response.warnings == [expected_warning]


async def test_normalization_warnings(test_query_handler: QueryHandler) -> None:
    """Preserve warnings for a transcript substitution with an incorrect reference."""
    response = await build_canonical_allele(
        "NM_004333.4:c.1799G>A", test_query_handler.normalize_handler
    )

    assert response.canonical_allele is None
    assert response.warnings == [
        "Unable to translate NM_004333.4:c.1799G>A",
        "Normalization did not produce a nucleotide defining allele.",
    ]


async def test_canonical_allele_endpoint() -> None:
    """Serialize the MTOR transcript example with a trimmed name and no members."""
    expression = "NM_004958.4:c.5992_5993del"

    async with AsyncClient(
        transport=ASGITransport(app=app), base_url="http://test"
    ) as client:
        response = await client.get(PATH, params={"variation": f"  {expression}  "})

    assert response.status_code == 200

    category = response.json()["canonical_allele"]
    CanonicalAllele.model_validate(category)
    assert category["name"] == expression
    assert "members" not in category

    (constraint,) = category["constraints"]
    assert constraint["allele"]["id"] == "ga4gh:VA.0TMQdMT2OBisJ9FI4tkzaBtxGB7r8FfJ"


@pytest.mark.parametrize("expression", [None, "", " \t "])
def test_required_expression(expression: str | None) -> None:
    """Identify missing and blank variation parameters during request validation."""
    params = {} if expression is None else {"variation": expression}

    response = TestClient(app).get(PATH, params=params)

    assert response.status_code == 422
    assert response.json()["detail"][0]["loc"] == ["query", "variation"]


def test_canonical_allele_openapi_example() -> None:
    """Document genomic and transcript requests and a valid response example."""
    spec = app.openapi()
    endpoint = spec["paths"][PATH]["get"]
    assert {"genomic", "transcript"} <= endpoint["parameters"][0]["examples"].keys()

    example = spec["components"]["schemas"]["CanonicalAlleleService"]["example"]
    CanonicalAllele.model_validate(example["canonical_allele"])
    assert "members" not in example["canonical_allele"]
