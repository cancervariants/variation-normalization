"""A module for the Protein Duplication Classifier."""

from variation.classifiers.classifier import Classifier
from variation.schemas.classification_response_schema import (
    Nomenclature,
    ProteinDuplicationClassification,
)
from variation.schemas.token_response_schema import Token, TokenType


class ProteinDuplicationClassifier(Classifier):
    """The Protein Duplication Classifier class."""

    def exact_match_candidates(self) -> list[list[TokenType]]:
        """Return the token match candidates for the protein duplication classification.

        :return: List of list of tokens, where order matters, that represent a protein
        duplication classification.
        """
        return [[TokenType.GENE, TokenType.PROTEIN_DUPLICATION]]

    def match(self, tokens: list[Token]) -> ProteinDuplicationClassification:
        """Return the protein duplication classification from a list of token matches.

        :param tokens: List of ordered tokens that are exact match candidates for a
            protein duplication classification
        :return: protein duplication classification for the list of matched tokens
        """
        gene_token, protein_dup_token = tokens

        return ProteinDuplicationClassification(
            matching_tokens=tokens,
            nomenclature=Nomenclature.FREE_TEXT,
            gene_token=gene_token,
            aa0=protein_dup_token.aa0,
            pos0=protein_dup_token.pos0,
            aa1=protein_dup_token.aa1,
            pos1=protein_dup_token.pos1,
        )
