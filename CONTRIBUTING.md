# Contributing to ctdcal

## Installing the package in developer mode
Clone the package using git:

```
$ git clone https://github.com/SIO-ODF/ctdcal.git
```

(Optional) Create a new virtual environment using the method of your choosing. Using venv:

```
$ python3.13 -m venv .venv
$ source .venv/bin/activate
```

Or using conda:

```
$ conda create -n ctdcal_devel python=3.13
$ conda activate ctdcal_devel
```

Install ctdcal in editable/developer mode (-e) with the [complete] tag to install development, documentation, testing, and QC required packages (all dependencies are defined in `pyproject.toml`):

```
$ pip install -e .[complete]
```

Note, for zshell, quotes are required:

```
$ pip install -e ".[complete]"
```

## Running tests and checks locally
Run the test suite, type checks, and linter before opening a pull request:

```
$ pytest -v --cov=ctdcal
$ mypy --config-file pyproject.toml
$ ruff check .
```

## Developing on new branch
Create feature/bug fix/etc. branch:

```
$ git checkout -b branch_name
```

Make changes and commit with a useful message:

```
$ git commit -m "useful commit message"
```

Push changes to GitHub:

```
$ git push origin branch_name
```

### Rules for pull request approval
* Test coverage must stay the same or increase. If you write new lines of code, you must write tests for it.
* Code must pass tests on entire testing matrix (python versions for linux/mac/windows).
* Code must be formatted properly (checked with `ruff`, configured in `pyproject.toml`).
* Code must be documented following [numpydoc style docstrings](https://numpydoc.readthedocs.io/en/latest/format.html) to be compatible with Sphinx auto-documentation.

## Making a release
Releases are published automatically by GitHub Actions (see [.github/workflows/](https://github.com/SIO-ODF/ctdcal/tree/main/.github/workflows)). The package version comes from the git tag through `setuptools-scm`, so there is no version number to edit by hand.

Before releasing, add an entry for the new version to [CHANGELOG.md](CHANGELOG.md).

### Test release on TestPyPI
With the branch up to date and pushed, tag the current commit with a new, unused test version:

```
$ git tag -a v0.1.1b2 -m ""
$ git push --tags
```

Pushing a `vX.Y.Z` tag triggers the TestPyPI workflow. Check the [Actions page](https://github.com/SIO-ODF/ctdcal/actions) to make sure the test release succeeded.

### Full release on PyPI
Check out and tag the commit to be released with the new version number (`vX.Y.Z`), then push the tag (this also triggers the TestPyPI workflow above):

```
$ git checkout <commit_hash>
$ git tag -a v0.2.0 -m ""
$ git push --tags
```

Then [create a new release](https://github.com/SIO-ODF/ctdcal/releases/new) on GitHub from that tag. Publishing the release triggers the workflow that uploads to PyPI.
