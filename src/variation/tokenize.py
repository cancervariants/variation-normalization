"""A module for tokenization."""

from functools import cached_property
from typing import TYPE_CHECKING

from variation.schemas.token_response_schema import Token, TokenType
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
    GnomadVCF,
    ProteinDeletion,
    ProteinDelIns,
    ProteinDuplication,
    ProteinFrameshift,
    ProteinInsertion,
    ProteinReferenceAgree,
    ProteinSubstitution,
)

if TYPE_CHECKING:
    from variation.tokenizers.tokenizer import Tokenizer

r"(\((\?|d+)_(\?|\d+)\))_(\((\?|\d+)_(\?|\d+)\))dup"


class TermTokens:
    """The tokens that one term in a query can be read as.

    A term can be read in more than one way: ``R24L`` is a protein substitution and
    also an alias for the gene RAD17. The classifier asks for the reading it needs.
    """

    def __init__(self, term: str, tokens: list[Token], gene_symbol: GeneSymbol) -> None:
        """Initialize the term tokens class.

        :param term: A term in a query
        :param tokens: The tokens found for the term, other than a gene token
        :param gene_symbol: Gene symbol tokenizer. It queries the gene normalizer, so
            it is only run if the gene token is asked for.
        """
        self.term = term
        self._tokens = {token.token_type: token for token in tokens}
        self._gene_symbol = gene_symbol

    @cached_property
    def _gene_token(self) -> Token | None:
        """Return the term as a gene token, if it is a gene."""
        return self._gene_symbol.match(self.term)

    def get(self, token_type: TokenType) -> Token | None:
        """Return the term as a token of a given type.

        :param token_type: The type of token wanted
        :return: Token of the given type if the term can be read as one, else `None`
        """
        if token_type == TokenType.GENE:
            return self._gene_token
        return self._tokens.get(token_type)


class Tokenize:
    """The tokenize class."""

    def __init__(self, gene_symbol: GeneSymbol) -> None:
        """Initialize the tokenize class."""
        self.gene_symbol = gene_symbol
        self.tokenizers: list[Tokenizer] = [
            HGVS(),
            GnomadVCF(),
            FreeTextCategorical(),
            # Substitution
            ProteinSubstitution(),
            GenomicSubstitution(),
            CdnaSubstitution(),
            # Reference Agree
            ProteinReferenceAgree(),
            CdnaGenomicReferenceAgree(),
            # Delins
            ProteinDelIns(),
            CdnaDelIns(),
            GenomicDelIns(),
            # Deletion
            ProteinDeletion(),
            CdnaDeletion(),
            GenomicDeletion(),
            # Frameshift
            ProteinFrameshift(),
            # Insertion
            ProteinInsertion(),
            CdnaInsertion(),
            GenomicInsertion(),
            # Duplication
            ProteinDuplication(),
            GenomicDuplication(),
        ]

    def perform(self, search_string: str, warnings: list[str]) -> list[TermTokens]:
        """Return the tokens for each term in a given search string

        :param search_string: The input string to search on
        :param warnings: List of warnings
        :return: The tokens found for each term
        """
        terms = search_string.split()

        tokens: list[TermTokens] = []
        for term in terms:
            if not term:
                continue

            matches = [
                token
                for tokenizer in self.tokenizers
                if (token := tokenizer.match(term))
            ]
            term_tokens = TermTokens(term, matches, self.gene_symbol)

            if not matches and not term_tokens.get(TokenType.GENE):
                warnings.append(f"Unable to tokenize: {term}")

            tokens.append(term_tokens)

        return tokens
