"""Module for testing validators"""

import pytest
import yaml

from tests import PROJECT_ROOT
from variation.validators import (
    Amplification,
    CdnaDeletion,
    CdnaDelIns,
    CdnaInsertion,
    CdnaReferenceAgree,
    CdnaSubstitution,
    GenomicDeletion,
    GenomicDeletionAmbiguous,
    GenomicDelIns,
    GenomicDuplication,
    GenomicDuplicationAmbiguous,
    GenomicInsertion,
    GenomicReferenceAgree,
    GenomicSubstitution,
    ProteinDeletion,
    ProteinDelIns,
    ProteinDuplication,
    ProteinInsertion,
    ProteinReferenceAgree,
    ProteinStopGain,
    ProteinSubstitution,
)


@pytest.fixture(scope="module")
def all_fixtures():
    """Create fixture for validators"""
    with (PROJECT_ROOT / "tests/fixtures/validators.yml").open() as stream:
        return yaml.safe_load(stream)


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("variant", "validator_cls"),
    [
        ("protein_substitution", ProteinSubstitution),
        ("cdna_substitution", CdnaSubstitution),
        ("genomic_substitution", GenomicSubstitution),
        ("protein_stop_gain", ProteinStopGain),
        ("protein_reference_agree", ProteinReferenceAgree),
        ("cdna_reference_agree", CdnaReferenceAgree),
        ("genomic_reference_agree", GenomicReferenceAgree),
        ("protein_delins", ProteinDelIns),
        ("cdna_delins", CdnaDelIns),
        ("genomic_delins", GenomicDelIns),
        ("protein_deletion", ProteinDeletion),
        ("cdna_deletion", CdnaDeletion),
        ("genomic_deletion", GenomicDeletion),
        ("genomic_deletion_ambiguous", GenomicDeletionAmbiguous),
        ("protein_insertion", ProteinInsertion),
        ("cdna_insertion", CdnaInsertion),
        ("genomic_insertion", GenomicInsertion),
        ("protein_duplication", ProteinDuplication),
        ("genomic_duplication", GenomicDuplication),
        ("genomic_duplication_ambiguous", GenomicDuplicationAmbiguous),
        ("amplification", Amplification),
    ],
)
async def test_validator(
    all_fixtures, variant, validator_cls, test_tokenizer, test_classifier, val_params
):
    """Check validator results for each variant type."""
    cases = all_fixtures[variant]
    validator = validator_cls(*val_params)
    # Amplifications are always valid once classified.
    labels = (
        ("should_match",)
        if variant == "amplification"
        else ("should_match", "should_not_match")
    )
    for label in labels:
        assert cases[label]
        for case in cases[label]:
            query = case["query"]
            tokens = test_tokenizer.perform(query, [])
            classification = test_classifier.perform(tokens)
            results = await validator.validate(classification)

            assert any(result.is_valid for result in results) == (
                label == "should_match"
            ), query
