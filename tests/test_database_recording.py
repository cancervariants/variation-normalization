"""Test the database recording's own parts; none of these needs a database."""

import json

import pytest

from tests.database_recording import (
    BasesNotRecordedError,
    LengthOnlySequence,
    decode_error,
    question_of_sql,
    recording_text,
)


def test_length_only_sequence_gives_its_length():
    """The callers of long fetches read only the length and the truth value."""
    sequence = LengthOnlySequence(12_345)
    assert len(sequence) == 12_345
    assert bool(sequence)
    assert not LengthOnlySequence(0)


@pytest.mark.parametrize(
    "read_bases",
    [
        str,
        list,
        lambda sequence: sequence[0:3],
        lambda sequence: sequence.upper(),
        lambda sequence: "A" in sequence,
        lambda sequence: sequence == "ACGT",
        lambda sequence: sequence + "A",
        lambda sequence: f"{sequence}",
    ],
)
def test_length_only_sequence_refuses_its_bases(read_bases):
    """Code that reads the bases of a sequence recorded as a length fails loudly."""
    with pytest.raises(BasesNotRecordedError):
        read_bases(LengthOnlySequence(12_345))


def test_sql_question_ignores_spacing():
    """A query that only changes its spacing asks the same question."""
    assert question_of_sql("SELECT a\n    FROM  t;") == question_of_sql(
        "SELECT a FROM t;"
    )
    assert question_of_sql("SELECT a FROM t;") != question_of_sql("SELECT b FROM t;")


def test_recorded_error_is_rebuilt():
    """A recorded ValueError is raised again with its message."""
    error = decode_error(
        {"$raises": {"module": "builtins", "name": "ValueError", "args": ["bad"]}}
    )
    assert isinstance(error, ValueError)
    assert error.args == ("bad",)


@pytest.mark.parametrize(
    ("module", "name"),
    [
        ("os", "system"),
        ("builtins", "eval"),
        ("builtins", "print"),
        ("builtins", "SystemExit"),
        ("asyncpg", "ValueError"),
    ],
)
def test_recorded_error_names_no_other_code(module, name):
    """The database recording cannot make replay call anything but an exception."""
    with pytest.raises(TypeError, match="not one of Python's own"):
        decode_error({"$raises": {"module": module, "name": name, "args": ["x"]}})


def test_recording_text_is_json_with_one_question_per_line():
    """The file reads back as written, and each question sits on its own line."""
    about = {"UTA schema": "uta_20241220"}
    answers = {"b question": [1, 2], "a question": "ACGT"}
    text = recording_text(about, answers)
    assert json.loads(text) == {"about": about, "answers": answers}
    lines = text.splitlines()
    assert lines[2] == '"a question":"ACGT",'
    assert lines[3] == '"b question":[1,2]'
