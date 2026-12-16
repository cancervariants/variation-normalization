"""Normalize variation expressions and annotate the selected VRS allele."""

import datetime
from typing import Literal
from urllib.parse import unquote

from cool_seq_tool.handlers import SeqRepoAccess
from cool_seq_tool.schemas import AnnotationLayer
from cool_seq_tool.sources import UtaDatabase
from ga4gh.vrs import models

from variation import __version__
from variation.classify import Classify
from variation.schemas.app_schemas import Endpoint
from variation.schemas.classification_response_schema import ClassificationType
from variation.schemas.normalize_response_schema import (
    HGVSDupDelModeOption,
    NormalizeService,
    ServiceMeta,
)
from variation.schemas.service_schema import ClinVarAssembly
from variation.schemas.token_response_schema import TokenType
from variation.schemas.translation_response_schema import (
    AC_PRIORITY_LABELS,
    TranslationResult,
    VrsSeqLocAcStatus,
)
from variation.schemas.validation_response_schema import ValidationSummary
from variation.to_vrs import ToVRS
from variation.tokenize import TermTokens, Tokenize
from variation.translate import Translate
from variation.utils import get_vrs_loc_seq, update_warnings_for_no_resp
from variation.validate import Validate


def _accession_sort_key(accession: str | None) -> tuple[str, int]:
    """Build a sort key for translations with the same priority.

    :param accession: Original accession, optionally followed by a version.
    :return: Accession name and numeric version. A missing name sorts as an
        empty string. Missing or nonnumeric versions sort as zero.
    """
    name, _, version = (accession or "").partition(".")
    return name, int(version) if version.isdecimal() else 0


class Normalize(ToVRS):
    """Select a normalized VRS variation from validated translations."""

    def __init__(
        self,
        seqrepo_access: SeqRepoAccess,
        tokenizer: Tokenize,
        classifier: Classify,
        validator: Validate,
        translator: Translate,
        uta: UtaDatabase,
    ) -> None:
        """Initialize Normalize class.

        :param seqrepo_access: Access to SeqRepo
        :param tokenizer: Tokenizer class for tokenizing
        :param classifier: Classifier class for classifying tokens
        :param validator: Validator class for validating valid inputs
        :param translator: Translating valid inputs
        :param UtaDatabase uta: Access to db containing alignment data
        """
        super().__init__(
            seqrepo_access,
            tokenizer,
            classifier,
            validator,
            translator,
        )
        self.uta = uta

    @staticmethod
    def _get_priority_translation_result(
        translations: list[TranslationResult], ac_status: VrsSeqLocAcStatus
    ) -> TranslationResult | None:
        """Select a translation with the requested accession status.

        Prefer translations that retain the original accession. Break ties by
        descending accession name and numeric version.

        :param translations: Candidate translations for the expression.
        :param ac_status: Required status of the sequence location accession.
        :return: Preferred translation, or ``None`` if none match.
        """
        preferred_translations = [
            t for t in translations if t.vrs_seq_loc_ac_status == ac_status
        ]
        len_preferred_translations = len(preferred_translations)

        # Need to handle cases where there are multiple translations.
        # Different `og_ac`'s can lead to different translation results.
        # We must be consistent in what we return in /normalize
        if len_preferred_translations > 1:
            preferred_translations.sort(
                key=lambda t: _accession_sort_key(t.og_ac),
                reverse=True,
            )
            og_ac_preferred_match = (
                [t for t in preferred_translations if t.og_ac == t.vrs_seq_loc_ac]
                or [None]
            )[0]

            # We'll first see if `og_ac` (starting ac) matches the `ac_status`
            # accession. If that doesn't match, we'll just sort the original
            # acs and return the first element. Later on, we'll want to figure
            # out a better way to do this.
            translation_result = og_ac_preferred_match or preferred_translations[0]
        elif len_preferred_translations == 1:
            translation_result = preferred_translations[0]
        else:
            translation_result = None

        return translation_result

    @staticmethod
    def get_hgvs_dup_del_mode(
        tokens: list[TermTokens],
        hgvs_dup_del_mode: HGVSDupDelModeOption | None = None,
        baseline_copies: int | None = None,
    ) -> tuple[HGVSDupDelModeOption | None, str | None]:
        """Get option to use for hgvs dup del mode

        :param tokens: The tokens found for each term in an input query
        :param hgvs_dup_del_mode: The hgvs dup del mode option provided in the input
            query. Mode to use for interpreting HGVS duplications and deletions.
            gnomad vcf token will always set to `HGVSDupDelModeOption.ALLELE`.
        :param baseline_copies: The baseline copies provided in the input query.
            Required when `hgvs_dup_del_mode == HGVSDupDelModeOption.COPY_NUMBER_COUNT`.
        :return: Tuple containing the hgvs dup del mode option and warnings
        """
        warning = None
        if len(tokens) == 1 and tokens[0].get(TokenType.GNOMAD_VCF):
            hgvs_dup_del_mode = HGVSDupDelModeOption.ALLELE
        else:
            if not hgvs_dup_del_mode:
                hgvs_dup_del_mode = HGVSDupDelModeOption.DEFAULT

            if (
                hgvs_dup_del_mode == HGVSDupDelModeOption.COPY_NUMBER_COUNT
                and not baseline_copies
            ):
                warning = f"{hgvs_dup_del_mode.value} mode requires `baseline_copies`"
                return None, warning

        return hgvs_dup_del_mode, warning

    def _get_location_seq(
        self,
        validation_summary: ValidationSummary,
        variation: dict,
        priority_translation_result: TranslationResult,
    ) -> str | None:
        """Fetch the reference sequence for an allele or copy number location.

        Skip amplifications and ambiguous genomic deletions or duplications.

        :param validation_summary: Validation results with at least one valid result.
        :param variation: VRS variation containing the location coordinates.
        :param priority_translation_result: Translation supplying the reference accession.
        :return: Reference sequence, or ``None`` if the accession or sequence is
            unavailable or the location is unsupported.
        """
        valid_result = validation_summary.valid_results[0]
        classification_type = valid_result.classification.classification_type
        if (
            classification_type
            not in {
                ClassificationType.GENOMIC_DELETION_AMBIGUOUS,
                ClassificationType.GENOMIC_DUPLICATION_AMBIGUOUS,
                ClassificationType.AMPLIFICATION,
            }
            and variation["type"] in {"Allele", "CopyNumberChange", "CopyNumberCount"}
            and priority_translation_result.vrs_seq_loc_ac
        ):
            return get_vrs_loc_seq(
                self.seqrepo_access,
                priority_translation_result.vrs_seq_loc_ac,
                variation["location"]["start"],
                variation["location"]["end"],
            )
        return None

    async def normalize(
        self,
        q: str,
        hgvs_dup_del_mode: HGVSDupDelModeOption | None = HGVSDupDelModeOption.DEFAULT,
        input_assembly: Literal[ClinVarAssembly.GRCH37, ClinVarAssembly.GRCH38]
        | None = None,
        baseline_copies: int | None = None,
        copy_change: models.CopyChange | None = None,
        *,
        annotate_sequence_reference: bool = False,
    ) -> NormalizeService:
        """Normalize a variation expression to a single VRS variation.

        Apply fully justified allele normalization, lift over to GRCh38, and
        select a preferred transcript where applicable.

        :param q: HGVS, gnomAD VCF, or free-text expression.
        :param hgvs_dup_del_mode: How to represent HGVS duplications and deletions.
        :param input_assembly: GRCh37 or GRCh38 for genomic free text and gnomAD VCF.
        :param baseline_copies: Baseline copy count required for copy number count mode.
        :param copy_change: Copy change for duplications and deletions in copy number
            change mode.
        :param annotate_sequence_reference: Set ``moleculeType`` and ``residueAlphabet``
            on the allele's sequence reference using the selected translation's
            annotation layer.
        :return: Service metadata, warnings, and the variation if normalization succeeds.
        """
        label = q.strip()
        variation = None
        warnings = []
        params = {
            "variation_query": q,
            "variation": variation,
            "warnings": warnings,
            "service_meta_": ServiceMeta(
                version=__version__,
                response_datetime=datetime.datetime.now(tz=datetime.UTC),
            ),
        }

        # Get tokens for input query
        tokens = self.tokenizer.perform(unquote(q.strip()), warnings)
        if warnings:
            update_warnings_for_no_resp(label, warnings)
            params["warnings"] = warnings
            return NormalizeService(**params)

        # Get HGVS dup del mode option to use
        hgvs_dup_del_mode, warning = self.get_hgvs_dup_del_mode(
            tokens, hgvs_dup_del_mode=hgvs_dup_del_mode, baseline_copies=baseline_copies
        )
        if hgvs_dup_del_mode is None:
            if warning:
                warnings.append(warning)
            update_warnings_for_no_resp(label, warnings)
            params["warnings"] = warnings
            return NormalizeService(**params)

        # Get classification for list of tokens
        classification = self.classifier.perform(tokens)
        if not classification:
            warnings.append(f"Unable to find classification for: {q}")
            params["warnings"] = warnings
            return NormalizeService(**params)

        # Get validation summary for classification
        validation_summary = await self.validator.perform(
            classification, input_assembly=input_assembly
        )
        if not validation_summary:
            update_warnings_for_no_resp(label, validation_summary.warnings)
            params["warnings"] = warnings
            return NormalizeService(**params)

        variation = None
        annotation_layer = None
        translation_result = None
        if validation_summary.valid_results:
            # Get translated VRS representations for valid results
            translations, warnings = await self.get_translations(
                validation_summary.valid_results,
                warnings,
                endpoint_name=Endpoint.NORMALIZE,
                hgvs_dup_del_mode=hgvs_dup_del_mode,
                baseline_copies=baseline_copies,
                copy_change=copy_change,
                do_liftover=True,
            )
            if translations:
                # Get prioritized translation result so that output is always the same
                for ac_status in AC_PRIORITY_LABELS:
                    translation_result = self._get_priority_translation_result(
                        translations, ac_status
                    )
                    if translation_result:
                        selected_classification = (
                            translation_result.validation_result.classification
                        )
                        annotation_layer = (
                            selected_classification.classification_type.annotation_layer
                        )
                        if (
                            translation_result.vrs_seq_loc_ac_status
                            == VrsSeqLocAcStatus.NA
                            and annotation_layer
                            in {AnnotationLayer.PROTEIN, AnnotationLayer.CDNA}
                        ):
                            warnings.append("Unable to find MANE representation")
                        break

                if translation_result and translation_result.vrs_variation:
                    variation = translation_result.vrs_variation
                    variation["location"]["sequence"] = self._get_location_seq(
                        validation_summary, variation, translation_result
                    )

                if not variation:
                    update_warnings_for_no_resp(label, warnings)
            else:
                update_warnings_for_no_resp(label, warnings)
        else:
            # No valid results were found for input query
            update_warnings_for_no_resp(label, warnings)

        params["variation"] = variation
        params["warnings"] = warnings
        response = NormalizeService(**params)
        vrs_variation = response.variation
        # If /to_vrs also needs these fields, use the translator's output annotation
        # layer when constructing the allele. Both paths can then avoid an alias lookup.
        if (
            annotate_sequence_reference
            and isinstance(vrs_variation, models.Allele)
            and isinstance(vrs_variation.location, models.SequenceLocation)
        ):
            sequence_reference = vrs_variation.location.sequenceReference
            if isinstance(sequence_reference, models.SequenceReference):
                if annotation_layer == AnnotationLayer.PROTEIN:
                    sequence_reference.moleculeType = models.MoleculeType.PROTEIN
                    sequence_reference.residueAlphabet = models.ResidueAlphabet.AA
                elif annotation_layer == AnnotationLayer.CDNA:
                    sequence_reference.moleculeType = models.MoleculeType.MRNA
                    sequence_reference.residueAlphabet = models.ResidueAlphabet.NA
                elif annotation_layer == AnnotationLayer.GENOMIC:
                    sequence_reference.moleculeType = models.MoleculeType.GENOMIC
                    sequence_reference.residueAlphabet = models.ResidueAlphabet.NA

        return response
