"""Module for classification."""

from typing import ClassVar

from variation.classifiers import (
    AmplificationClassifier,
    CdnaDeletionClassifier,
    CdnaDelInsClassifier,
    CdnaInsertionClassifier,
    CdnaReferenceAgreeClassifier,
    CdnaSubstitutionClassifier,
    GenomicDeletionAmbiguousClassifier,
    GenomicDeletionClassifier,
    GenomicDelInsClassifier,
    GenomicDuplicationAmbiguousClassifier,
    GenomicDuplicationClassifier,
    GenomicInsertionClassifier,
    GenomicReferenceAgreeClassifier,
    GenomicSubstitutionClassifier,
    GnomadVcfClassifier,
    HgvsClassifier,
    ProteinDeletionClassifier,
    ProteinDelInsClassifier,
    ProteinDuplicationClassifier,
    ProteinInsertionClassifier,
    ProteinReferenceAgreeClassifier,
    ProteinStopGainClassifier,
    ProteinSubstitutionClassifier,
)
from variation.classifiers.classifier import Classifier
from variation.schemas.classification_response_schema import Classification
from variation.schemas.token_response_schema import TokenType
from variation.tokenize import TermTokens


class Classify:
    """The classify class."""

    hgvs_classifier = HgvsClassifier()
    gnomad_vcf_classifier = GnomadVcfClassifier()
    classifiers: ClassVar[list[Classifier]] = [
        ProteinDelInsClassifier(),
        ProteinSubstitutionClassifier(),
        ProteinStopGainClassifier(),
        ProteinReferenceAgreeClassifier(),
        # A substitution with no c. or g. prefix is read as genomic before cDNA
        GenomicSubstitutionClassifier(),
        CdnaSubstitutionClassifier(),
        CdnaReferenceAgreeClassifier(),
        GenomicReferenceAgreeClassifier(),
        ProteinDelInsClassifier(),
        CdnaDelInsClassifier(),
        GenomicDelInsClassifier(),
        ProteinDeletionClassifier(),
        CdnaDeletionClassifier(),
        GenomicDeletionClassifier(),
        GenomicDeletionAmbiguousClassifier(),
        ProteinInsertionClassifier(),
        CdnaInsertionClassifier(),
        GenomicInsertionClassifier(),
        ProteinDuplicationClassifier(),
        GenomicDuplicationClassifier(),
        GenomicDuplicationAmbiguousClassifier(),
        AmplificationClassifier(),
    ]

    def perform(self, tokens: list[TermTokens]) -> Classification | None:
        """Classify the tokens found for each term in a query.

        A term can be read as more than one token. Each classifier selects the tokens
        that fit it, and the first classifier in `classifiers` that can do so wins.

        :param tokens: The tokens found for each term
        :return: Classification for the tokens if found
        """
        classification = None

        if len(tokens) == 1:
            if token := tokens[0].get(TokenType.HGVS):
                classification = self.hgvs_classifier.match(token)
            elif token := tokens[0].get(TokenType.GNOMAD_VCF):
                classification = self.gnomad_vcf_classifier.match(token)
        else:
            for classifier in self.classifiers:
                # We only do EXACT match candidates
                selected = classifier.select_tokens(tokens)
                if selected:
                    classification = classifier.match(selected)
                    if classification:
                        break

        return classification
