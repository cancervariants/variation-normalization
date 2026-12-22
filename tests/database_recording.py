"""Record the answers of the databases once, and replay them in later test runs.

The tests ask three databases: UTA (PostgreSQL), the gene normalizer (DynamoDB) and
SeqRepo (files). "The database recording" is every answer to every question, saved
in ``tests/data/database_recording/``, one file per database, each with the versions
of the data it came from.

A sequence longer than ``LONG_SEQUENCE_BASES`` is saved as its length: the code that
fetches one reads only its length. In replay it is a ``LengthOnlySequence``, which
raises if any code reads its bases.

The pytest option ``--databases`` picks the mode:

- ``live`` (the default): the databases answer, and nothing is recorded.
- ``replay``: no database is reached. Every question is answered from the database
  recording, and with the gene normalizer's default DynamoDB backend nothing connects
  when the service is built.
- ``record``: the databases answer, and this run's answers are added to the database
  recording. Answers to questions this run did not ask are kept.
- ``rewrite``: as ``record``, but the database recording keeps only this run's answers.

Record with ``PYTHONHASHSEED=0``: the gene normalizer builds lists from sets, whose
order changes with the hash seed, and two recordings are the same bytes only if it is
fixed.

A question is the name of a method and its arguments. The methods patched are the ones
that touch a database:

- UTA: ``UtaDatabase.execute_query``
- gene normalizer: ``QueryHandler.normalize`` and ``QueryHandler.search``
- SeqRepo: ``FastaDir.fetch``, ``FastaDir.fetch_seqinfo`` and ``SeqAliasDB.find_aliases``

In replay, what connects at construction is patched too: ``UtaDatabase.create_pool``,
``DynamoDbDatabase.__init__``, ``SeqRepo.__init__``, and the two ``__init__`` and
``__del__`` of the classes that open SeqRepo's files.
"""

import builtins
import datetime
import functools
import importlib.metadata
import json
import os
import sys
import warnings
from decimal import Decimal
from pathlib import Path

import gene.schemas
import pytest
from biocommons.seqrepo import SeqRepo
from biocommons.seqrepo.fastadir import FastaDir
from biocommons.seqrepo.seqaliasdb import SeqAliasDB
from cool_seq_tool.resources.data_files import DataFile, get_data_file
from cool_seq_tool.sources.uta_database import UtaDatabase
from gene.database.dynamodb import DynamoDbDatabase
from gene.query import QueryHandler

MODES = ("live", "replay", "record", "rewrite")
RECORDING_MODES = ("record", "rewrite")
RECORD_COMMAND = "PYTHONHASHSEED=0 pytest --databases=record"
RECORDING_DIR = Path(__file__).parent / "data" / "database_recording"
FILE_OF_CLASS = {
    "UtaDatabase": "uta.json",
    "QueryHandler": "gene.json",
    "FastaDir": "seqrepo.json",
    "SeqAliasDB": "seqrepo.json",
}
PACKAGES_IN_ABOUT = ("cool-seq-tool", "gene-normalizer", "biocommons.seqrepo")
LONG_SEQUENCE_BASES = 10_000
FIXED_RESPONSE_DATETIME = "1970-01-01 00:00:00.000000"
TIMESTAMP_FIELD = "response_datetime"
TIMESTAMP_PARENT = "service_meta_"
DECIMAL_TAG = "$decimal"
DATE_TAGS = {datetime.datetime: "$datetime", datetime.date: "$date"}
ROWS_TAG = "$rows"
ITERATOR_TAG = "$iterator"
LONG_SEQUENCE_TAG = "$bases"
RAISES_TAG = "$raises"


class ReplayMissError(LookupError):
    """A question was asked in replay that the database recording does not hold."""


class BasesNotRecordedError(LookupError):
    """Code read the bases of a sequence whose length alone was recorded."""


class LengthOnlySequence:
    """A long sequence of which the database recording holds only the length.

    ``len()`` and ``bool()`` work. Reading the bases raises ``BasesNotRecordedError``,
    so code that starts reading them fails instead of reading made-up bases.
    """

    def __init__(self, length: int) -> None:
        """Hold the length of the sequence."""
        self._length = length

    def __len__(self) -> int:
        """Return the length of the sequence."""
        return self._length

    def __repr__(self) -> str:
        """Name the stand-in and its length."""
        return f"LengthOnlySequence({self._length})"

    def _refuse(self, *_args: object, **_kwargs: object) -> None:
        """Raise: the bases of this sequence were not recorded."""
        msg = (
            f"The database recording holds only the length of this sequence "
            f"({self._length} bases), and code now reads its bases. Raise "
            f"LONG_SEQUENCE_BASES in tests/database_recording.py above "
            f"{self._length}, then record: {RECORD_COMMAND}"
        )
        raise BasesNotRecordedError(msg)

    __str__ = __iter__ = __getitem__ = __contains__ = _refuse
    __eq__ = __ne__ = __add__ = __radd__ = __mul__ = _refuse

    def __getattr__(self, name: str) -> object:
        """Refuse every string method, such as ``upper``."""
        if name.startswith("__"):
            raise AttributeError(name)
        return self._refuse()


class RecordedRow:
    """A UTA row as ``asyncpg.Record`` gives it: by index, by column name, or as values."""

    def __init__(self, columns: list[str], values: list) -> None:
        """Hold the column names and the values of one row."""
        self._columns = columns
        self._values = values

    def __getitem__(self, key: int | str):
        """Return a value by position or by column name."""
        if isinstance(key, str):
            return self._values[self._columns.index(key)]
        return self._values[key]

    def __iter__(self):
        """Iterate over the values, as a Record does."""
        return iter(self._values)

    def __len__(self) -> int:
        """Return the number of columns."""
        return len(self._values)

    def get(self, key: str, default=None):
        """Return the value of a column, or the default."""
        return self[key] if key in self._columns else default

    def keys(self) -> list[str]:
        """Return the column names."""
        return list(self._columns)

    def values(self) -> list:
        """Return the values."""
        return list(self._values)

    def __contains__(self, key: str) -> bool:
        """Return whether the row has this column, as a Record does."""
        return key in self._columns

    def items(self) -> list[tuple]:
        """Return (column name, value) pairs."""
        return list(zip(self._columns, self._values, strict=True))


class Recording:
    """The questions and answers of one run, and the mode that decides what to do.

    ``about`` names the data the answers came from. ``saved`` is the database
    recording as it was on disk, and ``answers`` holds this run's answers.
    """

    def __init__(self, mode: str) -> None:
        """Load the database recording, unless this run rewrites it."""
        self.mode = mode
        self.about: dict[str, str] = {
            package: importlib.metadata.version(package)
            for package in PACKAGES_IN_ABOUT
        }
        self.saved: dict = {"about": {}, "answers": {}}
        self.answers: dict[str, object] = {}
        self.conflicts: list[str] = []
        self.depth = {"UTA": 0, "gene": 0, "SeqRepo": 0}
        if mode != "rewrite":
            for path in sorted(RECORDING_DIR.glob("*.json")):
                saved_file = json.loads(path.read_text(encoding="utf-8"))
                self.saved["about"].update(saved_file["about"])
                self.saved["answers"].update(saved_file["answers"])
        if mode == "replay":
            self.answers = self.saved["answers"]
            warn_of_other_versions(self.saved["about"], self.about)


def versions_differing(saved_about: dict, about: dict) -> dict[str, tuple]:
    """Return (recorded, this run) for each version that both name and that differs."""
    return {
        name: (saved_about[name], version)
        for name, version in about.items()
        if saved_about.get(name, version) != version
    }


def warn_of_other_versions(saved_about: dict, about: dict) -> None:
    """Warn when a library is installed in another version than it was recorded with."""
    differing = versions_differing(saved_about, about)
    if differing:
        warnings.warn(
            "The database recording was made with other library versions "
            f"(recorded, installed): {differing}. Questions it lacks may follow.",
            stacklevel=2,
        )


RECORDING: Recording | None = None


def question_of(label: str, arguments: object) -> str:
    """Return the stable text that names one question."""
    return f"{label} {json.dumps(arguments, sort_keys=True, default=str)}"


def question_of_sql(query: str) -> str:
    """Return the question a SQL query asks, the same however its text is spaced."""
    return question_of("UtaDatabase.execute_query", [" ".join(query.split())])


def encode_value(value: object) -> object:
    """Return a value in a form JSON keeps exactly."""
    if value is None or isinstance(value, bool | int | float | str):
        return value
    if isinstance(value, Decimal):
        return {DECIMAL_TAG: str(value)}
    if isinstance(value, datetime.datetime | datetime.date):
        return {DATE_TAGS[type(value)]: value.isoformat()}
    if isinstance(value, list | tuple):
        return [encode_value(item) for item in value]
    if isinstance(value, dict):
        return {key: encode_value(item) for key, item in value.items()}
    msg = f"The database recording cannot hold a {type(value).__name__}: {value!r}"
    raise TypeError(msg)


def decode_value(value: object) -> object:
    """Return the value that ``encode_value`` made this from."""
    if isinstance(value, list):
        return [decode_value(item) for item in value]
    if isinstance(value, dict):
        if set(value) == {DECIMAL_TAG}:
            return Decimal(value[DECIMAL_TAG])
        for date_class, tag in DATE_TAGS.items():
            if set(value) == {tag}:
                return date_class.fromisoformat(value[tag])
        return {key: decode_value(item) for key, item in value.items()}
    return value


def encode_error(error: Exception) -> dict:
    """Return the answer that stands for an exception."""
    return {
        RAISES_TAG: {
            "module": type(error).__module__,
            "name": type(error).__qualname__,
            "args": [str(argument) for argument in error.args],
        }
    }


def decode_error(answer: dict) -> Exception:
    """Return the exception that ``encode_error`` made this from.

    Only Python's own exceptions are rebuilt, so that the database recording cannot
    name other code to run.
    """
    described = answer[RAISES_TAG]
    error_class = getattr(builtins, described["name"], None)
    if described["module"] != "builtins" or not (
        isinstance(error_class, type) and issubclass(error_class, Exception)
    ):
        msg = (
            "The database recording names an exception that is not one of Python's "
            f"own: {described['module']}.{described['name']}"
        )
        raise TypeError(msg)
    return error_class(*described["args"])


def keep(question: str, answer: object) -> None:
    """Keep one answer; note the question when it was answered two ways."""
    known = RECORDING.answers.setdefault(question, answer)
    if known != answer:
        RECORDING.conflicts.append(question)


def recorded(question: str) -> object:
    """Return the answer to a question, or say that the database recording lacks it."""
    if question not in RECORDING.answers:
        msg = (
            f"The database recording has no answer to the question {question[:500]!r}. "
            f"With the databases running, record it: {RECORD_COMMAND}"
        )
        raise ReplayMissError(msg)
    return RECORDING.answers[question]


def encode_uta(query: str, rows: list) -> dict:
    """Return UTA rows as column names once and a list of value lists.

    PostgreSQL may give the rows of a query without ``ORDER BY`` in any order, and
    the order changes from run to run. Those rows are sorted, so that two recordings
    of the same tests are the same bytes.
    """
    columns = list(rows[0].keys()) if rows else []
    value_lists = [encode_value(list(row.values())) for row in rows]
    if "ORDER BY" not in query.upper():
        value_lists.sort(key=lambda values: json.dumps(values, sort_keys=True))
    return {ROWS_TAG: [columns, value_lists]}


def decode_uta(answer: dict) -> list[RecordedRow]:
    """Return the rows that ``encode_uta`` made this from."""
    columns, value_lists = answer[ROWS_TAG]
    return [RecordedRow(columns, decode_value(values)) for values in value_lists]


def without_timestamp(dump: dict) -> dict:
    """Return a gene answer with the time it was made replaced by a fixed time."""
    dump[TIMESTAMP_PARENT][TIMESTAMP_FIELD] = FIXED_RESPONSE_DATETIME
    return dump


def patch_uta() -> None:
    """Patch the one method that every UTA query goes through."""

    original = UtaDatabase.execute_query

    async def execute_query(self, query):
        """Record or replay one SQL query."""
        question = question_of_sql(query)
        if RECORDING.mode == "replay":
            answer = recorded(question)
            if RAISES_TAG in answer:
                raise decode_error(answer)
            return decode_uta(answer)
        RECORDING.about["UTA schema"] = self.schema
        try:
            rows = await original(self, query)
        except Exception as error:
            keep(question, encode_error(error))
            raise
        keep(question, encode_uta(query, rows))
        return rows

    UtaDatabase.execute_query = execute_query


def patch_method(owner: type, name: str, service: str, answer_codec) -> None:
    """Patch a method of a class, so that its outermost call is recorded or replayed.

    ``answer_codec`` is a pair of functions: one turns an answer into JSON values, the
    other turns JSON values back into the answer. A call made inside another patched
    call of the same service goes straight to the original.
    """
    original = owner.__dict__[name]
    encode, decode = answer_codec
    label = f"{owner.__name__}.{name}"

    @functools.wraps(original)
    def patched(self, *args, **kwargs):
        """Record or replay one call."""
        if RECORDING.depth[service] > 0:
            return original(self, *args, **kwargs)
        question = question_of(label, [list(args), kwargs])
        if RECORDING.mode == "replay":
            answer = recorded(question)
            if RAISES_TAG in answer:
                raise decode_error(answer)
            return decode(answer)
        RECORDING.depth[service] += 1
        try:
            result = original(self, *args, **kwargs)
            if hasattr(result, "__next__"):
                result = list(result)
                handed_back = iter(result)
            else:
                handed_back = result
        except Exception as error:
            keep(question, encode_error(error))
            raise
        finally:
            RECORDING.depth[service] -= 1
        keep(question, encode(result))
        return handed_back

    setattr(owner, name, patched)


def encode_sequence(sequence: str) -> object:
    """Return a fetched sequence; one over the long limit is kept as its length."""
    if len(sequence) > LONG_SEQUENCE_BASES:
        return {LONG_SEQUENCE_TAG: len(sequence)}
    return sequence


def decode_sequence(answer: object) -> str | LengthOnlySequence:
    """Return the sequence that ``encode_sequence`` made this from."""
    if isinstance(answer, dict):
        return LengthOnlySequence(answer[LONG_SEQUENCE_TAG])
    return answer


def encode_aliases(aliases: object) -> dict:
    """Return the alias rows of ``find_aliases``, an iterator, as a list."""
    return {ITERATOR_TAG: encode_value(list(aliases))}


def decode_aliases(answer: dict) -> object:
    """Return an iterator over the alias rows that ``encode_aliases`` made this from."""
    return iter(decode_value(answer[ITERATOR_TAG]))


def encode_seqinfo(seqinfo: dict) -> dict:
    """Return the sequence information of ``fetch_seqinfo``."""
    return encode_value(dict(seqinfo))


def gene_codec(response_class_name: str) -> tuple:
    """Return the pair of functions that keep and rebuild a gene normalizer answer."""
    response_class = getattr(gene.schemas, response_class_name)

    def encode(response: object) -> dict:
        """Return the answer as JSON values, without the time it was made."""
        return without_timestamp(response.model_dump(mode="json"))

    def decode(answer: dict) -> object:
        """Return the response model that ``encode`` made this from."""
        return response_class.model_validate(answer)

    return encode, decode


def patch_gene_normalizer() -> None:
    """Patch the two methods that ask the gene normalizer."""

    patch_method(QueryHandler, "normalize", "gene", gene_codec("NormalizeService"))
    patch_method(QueryHandler, "search", "gene", gene_codec("SearchService"))


def patch_seqrepo() -> None:
    """Patch the three lowest methods that read SeqRepo's files.

    When recording, the SeqRepo snapshot's folder name is kept in ``about``.
    """

    if RECORDING.mode in RECORDING_MODES:
        original_init = SeqRepo.__init__

        @functools.wraps(original_init)
        def seqrepo_init(self, root_dir, *args, **kwargs) -> None:
            """Open SeqRepo, and keep the name of its snapshot."""
            RECORDING.about["SeqRepo snapshot"] = Path(root_dir).resolve().name
            original_init(self, root_dir, *args, **kwargs)

        SeqRepo.__init__ = seqrepo_init

    patch_method(
        SeqAliasDB, "find_aliases", "SeqRepo", (encode_aliases, decode_aliases)
    )
    patch_method(FastaDir, "fetch_seqinfo", "SeqRepo", (encode_seqinfo, decode_value))
    patch_method(FastaDir, "fetch", "SeqRepo", (encode_sequence, decode_sequence))


def patch_construction() -> None:
    """In replay, stop every class that connects or opens a file when it is built."""

    async def create_pool(self) -> None:
        """Create no connection pool."""

    def do_nothing(self, *args, **kwargs) -> None:
        """Open nothing."""

    def seqrepo_init(self, root_dir, upcase=True, **options) -> None:
        """Set what ``SeqRepo.__init__`` sets, without opening the files or checking them."""
        self._root_dir = root_dir
        self._upcase = upcase
        self._writeable = False
        self._check_same_thread = options.get("check_same_thread", False)
        self.use_sequenceproxy = options.get("use_sequenceproxy", True)
        self.sequences = FastaDir.__new__(FastaDir)
        self.aliases = SeqAliasDB.__new__(SeqAliasDB)

    UtaDatabase.create_pool = create_pool
    DynamoDbDatabase.__init__ = do_nothing
    SeqRepo.__init__ = seqrepo_init
    FastaDir.__init__ = do_nothing
    FastaDir.__del__ = do_nothing
    SeqAliasDB.__init__ = do_nothing
    SeqAliasDB.__del__ = do_nothing


def install(mode: str) -> None:
    """Patch the databases' classes for the mode; call before the service is built."""
    global RECORDING  # noqa: PLW0603
    if mode == "live":
        return
    if mode in RECORDING_MODES and os.environ.get("PYTHONHASHSEED") != "0":
        msg = (
            "Recording needs a fixed hash seed, or the gene normalizer's lists change "
            f"order from run to run. Run: {RECORD_COMMAND}"
        )
        raise pytest.UsageError(msg)
    RECORDING = Recording(mode)
    patch_uta()
    patch_gene_normalizer()
    patch_seqrepo()
    if mode == "replay":
        patch_construction()


def data_file_names() -> dict[str, str]:
    """Return the name of each data file cool-seq-tool reads, as found on this machine."""

    data_files = (
        DataFile.MANE_SUMMARY,
        DataFile.MANE_REFSEQ_GENOMIC,
        DataFile.LRG_REFSEQGENE,
    )
    return {
        data_file.value: get_data_file(data_file, from_local=True).name
        for data_file in data_files
    }


def recording_text(about: dict, answers: dict) -> str:
    """Return the database recording as JSON with one question and its answer per line.

    One line per question keeps the diff of a new recording to the questions that
    changed.
    """

    def compact(value: object) -> str:
        return json.dumps(value, sort_keys=True, separators=(",", ":"))

    answer_lines = ",\n".join(
        f"{compact(question)}:{compact(answers[question])}"
        for question in sorted(answers)
    )
    return f'{{"about":{compact(about)},\n"answers":{{\n{answer_lines}\n}}}}\n'


def save(session: pytest.Session) -> None:
    """Write the database recording, one file per database, all with the same ``about``.

    The same questions and answers give the same bytes.

    Nothing is written unless every test passed. ``record`` adds this run's answers to
    the saved ones, and refuses when the saved ones came from other data: mixing them
    would make a recording no database gives. A refusal fails the run.
    """
    if RECORDING is None or RECORDING.mode not in RECORDING_MODES:
        return
    if session.exitstatus != pytest.ExitCode.OK:
        sys.stderr.write("Nothing recorded: record only when every test passes.\n")
        return
    answers = RECORDING.answers
    about = {**RECORDING.about, **data_file_names()}
    if RECORDING.mode == "record":
        saved_about = RECORDING.saved["about"]
        differing = versions_differing(saved_about, about)
        if differing:
            sys.stderr.write(
                "Nothing recorded: the database recording came from other data. "
                f"Recorded with, and this run: {differing}. "
                "Record the whole suite again with --databases=rewrite.\n"
            )
            session.exitstatus = pytest.ExitCode.TESTS_FAILED
            return
        about = {**saved_about, **about}
        changed = [
            question
            for question, answer in answers.items()
            if RECORDING.saved["answers"].get(question, answer) != answer
        ]
        if changed:
            sys.stderr.write(
                f"{len(changed)} recorded answers changed. First: {changed[0][:200]}\n"
            )
        answers = {**RECORDING.saved["answers"], **answers}
    RECORDING_DIR.mkdir(parents=True, exist_ok=True)
    for file_name in sorted(set(FILE_OF_CLASS.values())):
        answers_of_file = {
            question: answer
            for question, answer in answers.items()
            if FILE_OF_CLASS[question.split(".", 1)[0]] == file_name
        }
        (RECORDING_DIR / file_name).write_text(
            recording_text(about, answers_of_file), encoding="utf-8"
        )
    if RECORDING.conflicts:
        sys.stderr.write(
            f"{len(RECORDING.conflicts)} questions were answered two ways; "
            f"the first answer was kept. First: {RECORDING.conflicts[0][:200]}\n"
        )
