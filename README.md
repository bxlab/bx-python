![PyPI Version](https://img.shields.io/pypi/v/bx-python)

[![Read the Docs](https://img.shields.io/readthedocs/bx-python.svg)](https://bx-python.readthedocs.io/)

# bx-python

The bx-python project is a Python library and associated set of scripts for rapid implementation of genome scale analyses. The library contains a variety of useful modules, but the particular strengths are:

  * Classes for reading and working with genome-scale multiple local alignments (in MAF, AXT, and LAV formats)
  * Generic data structure for indexing on disk files that contain blocks of data associated with intervals on various sequences (used, for example, to provide random access to individual alignments in huge files; optimized for use over network filesystems)
  * Data structures for working with intervals on sequences
    * "Binned bitsets" which act just like chromosome sized bit arrays, but lazily allocate regions and allow large blocks of all set or all unset bits to be stored compactly
    * "Intersecter" for performing fast intersection tests that preserve both query and target intervals and associated annotation

## Requirements

Testing requires liblzo, e.g. sudo apt-get install liblzo2-dev on Debian/Ubuntu.

## Installing

The package can be installed with pip:

```pip install bx-python```

It is available in [bioconda](https://anaconda.org/bioconda/bx-python) (recommended):

```conda install -c conda-forge -c bioconda bx-python```

It is available in [Debian](https://tracker.debian.org/pkg/python-bx) and [Ubuntu](https://packages.ubuntu.com/python3-bx):

```sudo apt install python3-bx```

Or can be built from a checkout of the repository:

```pip install .```

## Testing an installed wheel

Install the wheel and `pytest` in your test environment. Run the following from
the source checkout that matches the wheel so tests can find `test_data/`.
Target the installed `bx` package explicitly so pytest can load the compiled
extensions from the wheel.

```sh
bx_package_dir=$(python -c 'from pathlib import Path; import bx; print(Path(bx.__file__).parent)')
python -m pytest -c pytest.ini --import-mode=importlib \
    -o addopts=--doctest-modules "$bx_package_dir"
```

This command runs the packaged Python tests and doctests. The source-tree test
suite also runs Cython doctests and script tests via `tox -e test`. Install
`python-lzo` and liblzo to exercise the LZO tests.
