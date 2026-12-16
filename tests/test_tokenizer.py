"""Module for testing tokenizers"""

from unittest.mock import Mock

import pytest
import yaml

from tests import PROJECT_ROOT
from variation.schemas.token_response_schema import (
    AmplificationToken,
    CdnaDeletionToken,
    CdnaDelInsToken,
    CdnaInsertionToken,
    CdnaReferenceAgreeToken,
    CdnaSubstitutionToken,
    GeneToken,
    GenomicDeletionAmbiguousToken,
    GenomicDeletionToken,
    GenomicDelInsToken,
    GenomicDuplicationAmbiguousToken,
    GenomicDuplicationToken,
    GenomicInsertionToken,
    GenomicReferenceAgreeToken,
    GenomicSubstitutionToken,
    HgvsToken,
    ProteinDeletionToken,
    ProteinDelInsToken,
    ProteinDuplicationToken,
    ProteinFrameshiftToken,
    ProteinInsertionToken,
    ProteinReferenceAgreeToken,
    ProteinStopGainToken,
    ProteinSubstitutionToken,
)
from variation.tokenize import Tokenize
from variation.tokenizers import (
    HGVS,
    CdnaDeletion,
    CdnaDelIns,
    CdnaGenomicReferenceAgree,
    CdnaInsertion,
    CdnaSubstitution,
    FreeTextCategorical,
    GeneSymbol,
    GenomicDeletion,
    GenomicDelIns,
    GenomicDuplication,
    GenomicInsertion,
    GenomicSubstitution,
    ProteinDeletion,
    ProteinDelIns,
    ProteinDuplication,
    ProteinFrameshift,
    ProteinInsertion,
    ProteinReferenceAgree,
    ProteinSubstitution,
)


@pytest.fixture(scope="module")
def all_fixtures():
    """Create fixture for tokenizers"""
    with (PROJECT_ROOT / "tests/fixtures/tokenizers.yml").open() as stream:
        return yaml.safe_load(stream)


def test_gene_symbol(all_fixtures, test_gene_normalizer):
    """Resolve gene symbols, aliases and identifiers while preserving the input."""
    tokenizer = GeneSymbol(test_gene_normalizer)
    cases = all_fixtures["gene"]

    for case in cases["should_match"]:
        query = case["token"]
        token = tokenizer.match(query)

        assert isinstance(token, GeneToken), query
        assert token.input_string == query
        assert (
            token.token == token.matched_value == token.gene.name == case["symbol"]
        ), query

    for case in cases["should_not_match"]:
        assert tokenizer.match(case["token"]) is None, case["token"]


@pytest.mark.parametrize(
    ("variant", "tokenizer_cls", "expected_token"),
    [
        ("amplification", FreeTextCategorical, AmplificationToken),
        ("protein_substitution", ProteinSubstitution, ProteinSubstitutionToken),
        ("cdna_substitution", CdnaSubstitution, CdnaSubstitutionToken),
        ("genomic_substitution", GenomicSubstitution, GenomicSubstitutionToken),
        ("protein_stop_gain", ProteinSubstitution, ProteinStopGainToken),
        ("protein_reference_agree", ProteinReferenceAgree, ProteinReferenceAgreeToken),
        ("cdna_reference_agree", CdnaGenomicReferenceAgree, CdnaReferenceAgreeToken),
        (
            "genomic_reference_agree",
            CdnaGenomicReferenceAgree,
            GenomicReferenceAgreeToken,
        ),
        ("protein_delins", ProteinDelIns, ProteinDelInsToken),
        ("cdna_delins", CdnaDelIns, CdnaDelInsToken),
        ("genomic_delins", GenomicDelIns, GenomicDelInsToken),
        ("protein_deletion", ProteinDeletion, ProteinDeletionToken),
        ("cdna_deletion", CdnaDeletion, CdnaDeletionToken),
        ("genomic_deletion", GenomicDeletion, GenomicDeletionToken),
        ("genomic_deletion_ambiguous", GenomicDeletion, GenomicDeletionAmbiguousToken),
        ("protein_insertion", ProteinInsertion, ProteinInsertionToken),
        ("cdna_insertion", CdnaInsertion, CdnaInsertionToken),
        ("protein_frameshift", ProteinFrameshift, ProteinFrameshiftToken),
        ("genomic_insertion", GenomicInsertion, GenomicInsertionToken),
        ("protein_duplication", ProteinDuplication, ProteinDuplicationToken),
        ("genomic_duplication", GenomicDuplication, GenomicDuplicationToken),
        (
            "genomic_duplication_ambiguous",
            GenomicDuplication,
            GenomicDuplicationAmbiguousToken,
        ),
        ("hgvs", HGVS, HgvsToken),
    ],
)
def test_tokenizer(all_fixtures, variant, tokenizer_cls, expected_token):
    """Check tokenizer results for each variant type."""
    cases = all_fixtures[variant]
    tokenizer = tokenizer_cls()
    for label in ("should_match", "should_not_match"):
        assert cases[label]
        for case in cases[label]:
            query = case["token"]
            token = tokenizer.match(query)

            assert isinstance(token, expected_token) == (label == "should_match"), query


@pytest.mark.parametrize(
    "query", ["ENST00000456328.2:n.100A>G", "NM_000551.3:r.100a>g"]
)
def test_tokenize_unsupported_hgvs_coordinate(query):
    """Unsupported HGVS coordinates emit a warning instead of raising."""
    gene_symbol = Mock(spec=GeneSymbol)
    gene_symbol.match.return_value = None
    warnings = []

    Tokenize(gene_symbol).perform(query, warnings)

    assert f"Unable to tokenize: {query}" in warnings
