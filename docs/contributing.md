# Contributing to Variation Normalization

## Before you start

1. Check the open issues and pull requests before starting work.
2. For a substantial change, share your approach in a new or existing issue or start a GitHub discussion.
3. Keep each pull request focused on one change and include tests or
   documentation when they are relevant.

## Development branches

If you are not a repository maintainer, first [fork the repository on
GitHub](https://github.com/cancervariants/variation-normalization/fork).

Create your branch from `staging`.

```shell
git clone https://github.com/<your-user>/variation-normalization.git
cd variation-normalization
git remote add upstream https://github.com/cancervariants/variation-normalization.git
git fetch upstream staging
git switch -c <short-description> upstream/staging
```

Open feature and bug-fix pull requests against `staging`. The `main` branch holds released code.

## Docker development setup

Use [compose-dev.yaml](https://github.com/cancervariants/variation-normalization/blob/main/compose-dev.yaml)
to build the API from your checkout. It also starts UTA and the Gene Normalizer
database. The [installation guide](installation.md#docker-recommended) describes
the published image setup in `compose.yaml`.

After creating your contribution branch, prepare the
[SeqRepo snapshot and UTA dump](installation.md#prepare-the-data). Run these
commands from the repository root:

```shell
export VERSION=$(git describe --tags --abbrev=0)
docker volume create uta_vol
docker compose -f compose-dev.yaml up --build -d
```

Follow the logs during the initial UTA load:

```shell
docker compose -f compose-dev.yaml logs -f
```

Once the databases are initialized, open <http://localhost:8001/variation>.
If the API started before UTA finished loading, restart it:

```shell
docker compose -f compose-dev.yaml restart api
```

The image contains a copy of your source. Rebuild after changing Python code:

```shell
docker compose -f compose-dev.yaml up --build -d api
```

Stop the development services with:

```shell
docker compose -f compose-dev.yaml down
```

Use one Compose setup at a time: both files use the same service ports and
external `uta_vol` volume. The volume retains UTA data across shutdowns.

## Python development environment

To run tests and code checks on the host, use Python 3.11 or newer and install
the development and test dependencies:

```shell
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev,tests]'
```

The full test suite needs the [required resources](installation.md#required-resources).
With the development containers running, configure the host's
[UTA connection](installation.md#uta),
[Gene Normalizer connection](installation.md#gene-normalizer), and
`SEQREPO_ROOT_DIR` pointing to the local snapshot directory.

## Run checks locally

Run the test suite from the repository root:

```shell
pytest tests/
```

## Tests and the database recording

The tests ask UTA, the Gene Normalizer database and SeqRepo. Every answer they get is
saved in `tests/data/database_recording/`, one file per database, so the tests can
run without the databases:

```shell
pytest tests/ --databases=replay
```

Replay and recording both read cool-seq-tool's data files: the MANE summary, the MANE
RefSeq GFF, `LRG_RefSeqGene` and the two liftover chain files. Use the ones the
database recording was made with. This script downloads them, unpacks the committed
`LRG_RefSeqGene` (NCBI keeps only the latest), and checks each against
`tests/data/data_files.sha256`; delete a downloaded file that fails the check and run
it again. CI runs it too:

```shell
tests/data/get_data_files.sh ~/variation-test-data
export MANE_SUMMARY_PATH=~/variation-test-data/ncbi_mane_summary_1.5.txt
export MANE_REFSEQ_GENOMIC_PATH=~/variation-test-data/ncbi_mane_refseq_genomic_1.5.gff
export LRG_REFSEQGENE_PATH=~/variation-test-data/ncbi_lrg_refseqgene_20261219.tsv
export LIFTOVER_CHAIN_37_TO_38=~/variation-test-data/hg19ToHg38.over.chain
export LIFTOVER_CHAIN_38_TO_37=~/variation-test-data/hg38ToHg19.over.chain
```

A new test that asks the databases something new fails in replay, and names the
question. With the databases running, add its answers to the database recording:

```shell
PYTHONHASHSEED=0 pytest tests/ --databases=record
```

`record` adds this run's answers and keeps the others, so one test file is enough. It
writes nothing unless every test passes. `PYTHONHASHSEED=0` is required: the Gene
Normalizer builds lists from sets, whose order changes with the hash seed.

The `about` entry of each file names what the answers came from: the UTA schema, the
SeqRepo snapshot, the versions of cool-seq-tool, gene-normalizer and
biocommons.seqrepo, and the MANE and `LRG_RefSeqGene` files. When any of these
differs, `record` refuses to mix the two and the run fails. Record the whole suite
again, which drops the answers no test asks any more:

```shell
PYTHONHASHSEED=0 pytest tests/ --databases=rewrite
```

Commit the database recording with the test. `record` says how many recorded answers
changed. Expect one: a UTA answer whose rows tie on the `ORDER BY`, which PostgreSQL
returns in any order.

To move to newer data files (a new MANE release, today's `LRG_RefSeqGene`, or
liftover chain files the source replaced):

1. In `tests/data/get_data_files.sh`, change the file's URL and name. For
   `LRG_RefSeqGene`, commit the new file gzipped, with its date in the name, in place
   of the old one, and change the name in the `gunzip` line.
2. Run `get_data_files.sh` into an empty directory. Its check fails, but leaves the
   unpacked files in place. Put the output of `sha256sum` on the unpacked files in
   `tests/data/data_files.sha256`.
3. Change the file paths in `.github/workflows/checks.yaml` and in the `export` lines
   above, and run those lines again.
4. With the databases running, record the whole suite again with `--databases=rewrite`.

A downloaded file that keeps failing the check has been replaced at its source. Its URL
and name stay the same: do step 2, then run the tests in replay, and record again only
if they ask a question the database recording lacks.

Format and lint the code with the project's configured Ruff version:

```shell
python3 -m ruff format .
python3 -m ruff check --fix .
```

Install the pre-commit hooks before making the first commit, then run them on
all files when needed:

```shell
prek install
prek run --all-files
```

CI installs dependencies and runs Ruff and pre-commit. If a missing resource
prevents a local check, mention it in the pull request and list the checks you ran.

## Pull request checklist

Before opening a pull request:

- [ ] The branch is based on the latest `staging` branch.
- [ ] The change is limited to the issue or goal being addressed.
- [ ] Tests cover changed behavior, or the pull request explains why tests
      are not applicable.
- [ ] `pytest tests/` passes when the required resources are available.
- [ ] Ruff and pre-commit checks pass.
- [ ] Documentation and examples are updated when behavior or setup changes.
- [ ] The pull request description summarizes the change and lists the
      validation commands and results.
- [ ] The relevant issue is linked in the pull request description.

## Dependency changes

Keep dependency declarations consistent:

- Add or update published package dependencies in `pyproject.toml`.
- Regenerate `requirements.txt` for the Elastic Beanstalk deployment with
  `uv pip compile pyproject.toml -o requirements.txt --no-annotate` when
  production dependencies change.
- Keep the fallback `Pipfile` in sync with production dependency changes.
- Development and test dependencies belong in the optional dependency groups
  in `pyproject.toml`.

## Reporting security issues

Report vulnerabilities privately through the repository's security reporting process.

## Documentation

Install the documentation tools and preview the site:

```shell
python3 -m pip install '.[docs]'
zensical serve
```

Check the site before submitting a change:

```shell
zensical build --clean --strict
```

Edit pages in `docs/`. API reference pages in `docs/api/` use `mkdocstrings`
directives to render Python signatures and Sphinx-style docstrings from
`src/variation`. Add a Markdown page and a navigation entry in `zensical.toml`
when documenting another module.
