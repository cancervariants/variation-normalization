"""Module for testing classifiers"""

import pytest
import yaml

from tests import PROJECT_ROOT
from variation.schemas.classification_response_schema import (
    AmplificationClassification,
    CdnaDeletionClassification,
    CdnaDelInsClassification,
    CdnaInsertionClassification,
    CdnaReferenceAgreeClassification,
    CdnaSubstitutionClassification,
    GenomicDeletionAmbiguousClassification,
    GenomicDeletionClassification,
    GenomicDelInsClassification,
    GenomicDuplicationAmbiguousClassification,
    GenomicDuplicationClassification,
    GenomicInsertionClassification,
    GenomicReferenceAgreeClassification,
    GenomicSubstitutionClassification,
    ProteinDeletionClassification,
    ProteinDelInsClassification,
    ProteinDuplicationClassification,
    ProteinInsertionClassification,
    ProteinReferenceAgreeClassification,
    ProteinStopGainClassification,
    ProteinSubstitutionClassification,
)


@pytest.fixture(scope="module")
def all_fixtures():
    """Create fixture for classifiers"""
    with (PROJECT_ROOT / "tests/fixtures/classifiers.yml").open() as stream:
        return yaml.safe_load(stream)


@pytest.mark.parametrize(
    ("variant", "expected_classification"),
    [
        ("amplification", AmplificationClassification),
        ("protein_substitution", ProteinSubstitutionClassification),
        ("cdna_substitution", CdnaSubstitutionClassification),
        ("genomic_substitution", GenomicSubstitutionClassification),
        ("protein_stop_gain", ProteinStopGainClassification),
        ("protein_reference_agree", ProteinReferenceAgreeClassification),
        ("cdna_reference_agree", CdnaReferenceAgreeClassification),
        ("genomic_reference_agree", GenomicReferenceAgreeClassification),
        ("protein_delins", ProteinDelInsClassification),
        ("cdna_delins", CdnaDelInsClassification),
        ("genomic_delins", GenomicDelInsClassification),
        ("protein_deletion", ProteinDeletionClassification),
        ("cdna_deletion", CdnaDeletionClassification),
        ("genomic_deletion", GenomicDeletionClassification),
        ("genomic_deletion_ambiguous", GenomicDeletionAmbiguousClassification),
        ("protein_insertion", ProteinInsertionClassification),
        ("cdna_insertion", CdnaInsertionClassification),
        ("genomic_insertion", GenomicInsertionClassification),
        ("protein_duplication", ProteinDuplicationClassification),
        ("genomic_duplication", GenomicDuplicationClassification),
        ("genomic_duplication_ambiguous", GenomicDuplicationAmbiguousClassification),
    ],
)
def test_classifier(
    all_fixtures, variant, expected_classification, test_tokenizer, test_classifier
):
    """Check classifier results for each variant type."""
    cases = all_fixtures[variant]
    for label in ("should_match", "should_not_match"):
        assert cases[label]
        for case in cases[label]:
            query = case["query"]
            tokens = test_tokenizer.perform(query, [])
            classification = test_classifier.perform(tokens)

            if label == "should_match":
                assert isinstance(classification, expected_classification), query
            else:
                assert classification is None, query
