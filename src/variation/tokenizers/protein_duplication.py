"""A module for tokenizing Protein Duplications."""

from bioutils.sequences import aa1_to_aa3, aa3_to_aa1

from variation.regex import PROTEIN_DUPLICATION
from variation.schemas.token_response_schema import ProteinDuplicationToken
from variation.tokenizers.tokenizer import Tokenizer


class ProteinDuplication(Tokenizer):
    """Class for tokenizing Duplications on the protein reference sequence."""

    def match(self, input_string: str) -> ProteinDuplicationToken | None:
        """Return a ProteinDuplicationToken match if one exists.

        :param input_string: The input string to match
        :return: A ProteinDuplicationToken if a match exists.
            Otherwise, None.
        """
        og_input_string = input_string

        if input_string.startswith(("(p.", "p.(")) and input_string.endswith(")"):
            input_string = input_string[3:-1]
        elif input_string.startswith("p."):
            input_string = input_string[2:]
        elif input_string[0] == "(" and input_string[-1] == ")":
            input_string = input_string[1:-1]

        match = PROTEIN_DUPLICATION.match(input_string)
        if match:
            match_dict = match.groupdict()

            aa0 = match_dict["aa0"]
            pos0 = int(match_dict["pos0"])
            aa1 = match_dict["aa1"]
            pos1 = int(match_dict["pos1"]) if match_dict["pos1"] else None

            # One letter codes for aa0 and aa1
            one_letter_aa0 = None
            one_letter_aa1 = None

            # Should use the same 1 or 3 letter AA codes
            try:
                # see if it's 1 AA already
                aa1_to_aa3(aa0)

                if aa1:
                    aa1_to_aa3(aa1)
            except KeyError:
                # maybe 3 letter AA code was used
                try:
                    one_letter_aa0 = aa3_to_aa1(aa0)

                    if aa1:
                        one_letter_aa1 = aa3_to_aa1(aa1)
                except KeyError:
                    pass
            else:
                one_letter_aa0 = aa0
                one_letter_aa1 = aa1

            # Each end of the range must name exactly one amino acid. The conversions
            # above also accept a sequence: `HH`, `HisHis`, and `HIS` as H, I, S
            ends = [one_letter_aa0] if aa1 is None else [one_letter_aa0, one_letter_aa1]
            if all(end is not None and len(end) == 1 for end in ends):
                return ProteinDuplicationToken(
                    input_string=og_input_string,
                    token=og_input_string,
                    aa0=one_letter_aa0,
                    pos0=pos0,
                    aa1=one_letter_aa1,
                    pos1=pos1,
                )
        return None
