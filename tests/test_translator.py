"""Module for testing translators"""

import pytest
import yaml

from tests import PROJECT_ROOT
from tests.conftest import _vrs_id_and_digest_existence_checks
from variation.hgvs_dup_del_mode import HGVSDupDelMode
from variation.translators import (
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
from variation.validate import Validate
from variation.vrs_representation import VRSRepresentation


@pytest.fixture(scope="module")
def all_fixtures():
    """Create fixture for translators"""
    with (PROJECT_ROOT / "tests/fixtures/translators.yml").open() as stream:
        return yaml.safe_load(stream)


@pytest.fixture(scope="module")
def trans_params(test_cool_seq_tool):
    """Create fixture for translator params"""
    vrs_representation = VRSRepresentation(test_cool_seq_tool.seqrepo_access)
    hgvs_dup_del_mode = HGVSDupDelMode(test_cool_seq_tool.seqrepo_access)
    return [
        test_cool_seq_tool.seqrepo_access,
        test_cool_seq_tool.mane_transcript,
        test_cool_seq_tool.uta_db,
        vrs_representation,
        hgvs_dup_del_mode,
    ]


@pytest.fixture(scope="module")
def test_validator(val_params):
    """Create fixture for validate class"""
    return Validate(*val_params)


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("variant", "translator_cls"),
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
async def test_translator(
    all_fixtures,
    variant,
    translator_cls,
    test_tokenizer,
    test_classifier,
    test_validator,
    trans_params,
):
    """Check translator results for each variant type."""
    cases = all_fixtures[variant]
    translator = translator_cls(*trans_params)
    assert cases["tests"]
    for case in cases["tests"]:
        query = case["query"]
        expected = case["variations"]

        tokens = test_tokenizer.perform(query, [])
        classification = test_classifier.perform(tokens)
        validation_summary = await test_validator.perform(classification)
        translations = []
        for vr in validation_summary.valid_results:
            translation_result = await translator.translate(vr, [])
            vrs_variation = translation_result.vrs_variation
            _vrs_id_and_digest_existence_checks(vrs_variation)

            if vrs_variation and vrs_variation not in translations:
                assert vrs_variation in expected, query
                translations.append(vrs_variation)

        assert len(translations) == len(expected), query
