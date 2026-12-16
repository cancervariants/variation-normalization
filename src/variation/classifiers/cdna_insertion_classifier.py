"""A module for the Cdna insertion Classifier."""

from variation.classifiers.classifier import Classifier
from variation.schemas.classification_response_schema import (
    CdnaInsertionClassification,
    Nomenclature,
)
from variation.schemas.token_response_schema import Token, TokenType


class CdnaInsertionClassifier(Classifier):
    """The Cdna insertion Classifier class."""

    def exact_match_candidates(self) -> list[list[TokenType]]:
        """Return the token match candidates for the cdna insertion classification.

        :return: List of list of tokens, where order matters, that represent a cdna
        insertion classification.
        """
        return [
            [TokenType.GENE, TokenType.CDNA_INSERTION],
            [
                TokenType.GENE,
                TokenType.PROTEIN_DELETION,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_DELINS,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_DUPLICATION,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_FRAMESHIFT,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_INSERTION,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_REFERENCE_AGREE,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_STOP_GAIN,
                TokenType.CDNA_INSERTION,
            ],
            [
                TokenType.GENE,
                TokenType.PROTEIN_SUBSTITUTION,
                TokenType.CDNA_INSERTION,
            ],
        ]

    def match(self, tokens: list[Token]) -> CdnaInsertionClassification:
        """Return the cdna insertion classification from a list of token matches.

        :param tokens: List of ordered tokens that are exact match candidates for a
            cdna insertion classification
        :return: cdna insertion classification for the list of matched tokens
        """
        gene_token, cdna_ins_token = self.split_gene_cdna_tokens(tokens)

        return CdnaInsertionClassification(
            matching_tokens=tokens,
            nomenclature=Nomenclature.FREE_TEXT,
            gene_token=gene_token,
            pos0=cdna_ins_token.pos0,
            pos1=cdna_ins_token.pos1,
            inserted_sequence=cdna_ins_token.inserted_sequence,
        )
