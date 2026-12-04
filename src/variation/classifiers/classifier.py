"""Module for Classification methods."""

from abc import ABC, abstractmethod

from variation.schemas.classification_response_schema import Classification
from variation.schemas.token_response_schema import Token, TokenType
from variation.tokenize import TermTokens


class Classifier(ABC):
    """The Classifier class."""

    @abstractmethod
    def match(self, tokens: list[Token]) -> Classification | None:
        """Return the classification from a list of token matches.

        :param tokens: List of ordered tokens that are exact match candidates for a
            given classification
        :return: A classification for the list of matched tokens
        """

    @abstractmethod
    def exact_match_candidates(self) -> list[list[TokenType]]:
        """Return the token match candidates for a given classification.

        :return: List of list of tokens, where order matters, that represent a given
            classification.
        """

    @staticmethod
    def split_gene_cdna_tokens(tokens: list[Token]) -> tuple[Token, Token]:
        """Split parsed HGVS tokens into gene and cDNA change token components.

        Supports token lists with either two elements
        (``gene``, ``cdna_change``) or three elements
        (``gene``, ``protein_change``, ``cdna_change``).

        :param tokens: Parsed HGVS tokens
        :return: A tuple containing the gene symbol and cDNA change tokens
        """
        if len(tokens) == 2:
            gene_token, cdna_change_token = tokens
        else:
            gene_token, _, cdna_change_token = tokens

        return gene_token, cdna_change_token

    def select_tokens(self, tokens: list[TermTokens]) -> list[Token] | None:
        """Select the token for each term that fits a given classification

        A term can be read as more than one token: ``R24L`` is an alias for the gene
        RAD17 and also a protein substitution. The token chosen for a term is the one
        whose type the classification needs in that position.

        :param tokens: The tokens found for each term in an input query
        :return: A list with one token per term, where order matters, that represents
            a given classification. `None` if the terms do not fit the classification.
        """
        for token_types in self.exact_match_candidates():
            if len(token_types) != len(tokens):
                continue

            selected: list[Token] = []
            for term_tokens, token_type in zip(tokens, token_types, strict=True):
                token = term_tokens.get(token_type)
                if token is None:
                    break
                selected.append(token)
            else:
                return selected

        return None
