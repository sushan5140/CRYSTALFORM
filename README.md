# CRYSTALFORM

SUSAN Panjugula · v0.1.0 · [BSD-3-Clause](LICENSE)

[![Release](https://img.shields.io/badge/release-v0.1.0-1769aa)](https://github.com/sushan5140/CRYSTALFORM/releases/tag/v0.1.0) [![CI](https://github.com/sushan5140/CRYSTALFORM/actions/workflows/tests.yml/badge.svg)](https://github.com/sushan5140/CRYSTALFORM/actions/runs/52985485954) [![BSD-3-Clause](https://img.shields.io/badge/license-BSD--3--Clause-5b6770)](LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25838468.svg)](https://doi.org/10.5281/zenodo.25838468) [![PyPI](https://img.shields.io/pypi/v/crystalform-spectra)](https://pypi.org/project/crystalform-spectra/0.1.0/)

**[Try the interactive Explorer](https://crystalform-explorer.vercel.app) · [Download v0.1.0](https://github.com/sushan5140/CRYSTALFORM/releases/tag/v0.1.0) · [Install from PyPI](https://pypi.org/project/crystalform-spectra/0.1.0/) · [Cite this version](https://doi.org/10.5281/zenodo.25838468)**

**Can a signal with 50% pattern A be indistinguishable from pure B?** Yes. At four positions, each recipe produces exactly one quarter of the signal. The two explanations agree before any blur is applied.

Open the [live Explorer](https://crystalform-explorer.vercel.app) or [index.html](index.html) locally to compare the recipes. Change the A share, nudge the second shift, switch between Gaussian and line views, then save a JSON witness at a matching setting. The explorer works offline and uses synthetic signals.

## Start in one minute

Extract the source folder, open a terminal there and use Python 3.10 or later. The core has no runtime dependencies.

```sh
python -m crystalform verify examples/witness.json
python -m crystalform analyze examples/masking.json --share 1/4 --witness quarter.json
python -m crystalform verify quarter.json
python -m crystalform analyze examples/third.json --share 1/3
python -m crystalform readings 1e-11
```

The first check returns four weights of 1/4. The quarter-share case returns 3/8, 3/8, 1/8 and 1/8 at positions 0 through 3. The third model has six lines of 1/6. The last command uses a **different experiment** and returns 14 ideal bins. The witness option creates a new file and will refuse to overwrite an existing one.

Install the published version from PyPI (Python 3.10 or later):

```sh
python -m pip install crystalform-spectra==0.1.0
crystalform readings 5e-13
```

For offline installation, download the versioned wheel from the [GitHub release](https://github.com/sushan5140/CRYSTALFORM/releases/tag/v0.1.0) and run `python -m pip install --no-index crystalform_spectra-0.1.0-py3-none-any.whl`.

## Supply two patterns

```python
from crystalform import analyze, verify

model = {
    "A": {"lines": [[0, "1/2"], [3, "1/2"]], "shifts": [0, "1/10"]},
    "B": {"lines": [[0, "1/2"], [1, "1/2"]], "shifts": [0, "21/10"]},
}
answer = analyze(model, share="1/2")
if answer["A"]["status"] == "exact_match":
    print(verify(answer["A"]["witness"]))
```

Each line is [integer offset, positive rational weight]. The weights of each pattern sum to one. Shifts are closed intervals. A copy moves as one unit, and copies can have different shifts. Use a common lattice unit. Integers, exact strings such as "0.1" and Python Fraction objects are accepted. Write fractional JSON inputs as strings. Binary floats are rejected.

- **exact_match** gives an explicit mixture and a pure rival producing identical unblurred line measures. The A entry asks whether A can be hidden in pure B. The B entry asks the reverse.
- **no_exact_match** rules out that exact equality in the specified direction at the given share. A particular instrument can still lose information.
- **unknown** means a search limit was reached. Try a smaller model.
- **max_share** is the largest share within the tested range (0, 1/2], or zero if no positive share is possible. The witness checker verifies equality only. It does not certify optimality.

The search targets small exact inputs. It caps each pattern at eight lines, each residue cell at 18 columns and each direction at 30,000 candidate supports. It can be slow near those limits. Use locally with trusted, reasonably sized rational inputs.

## Scientific scope

[Mathematics](docs/METHOD.md) explains why the finite search handles continuous shifts and when equality can break. [Reading limits](docs/READINGS.md) documents the separate M10 detector experiment. [Checks](docs/VERIFY.md) covers the example files, test commands and optional determinant replay.

This software explores a mathematical model. Its signal shares carry no calibrated material composition, detection probability or noise guarantee. The project makes no historical priority or peer review claim. [Credits and distribution](NOTICE.md).

## Reproduce or contribute

Try producing another exact witness under the same model assumptions or share a minimal counterexample with the input, exact fractions and version. [Open an issue](https://github.com/sushan5140/CRYSTALFORM/issues) to report a reproducible result or a limitation.

## License and citation

Copyright (c) 2026, SUSAN Panjugula. Licensed under [BSD-3-Clause](LICENSE). Version DOI: [10.5281/zenodo.25838468](https://doi.org/10.5281/zenodo.25838468). See [CITATION.cff](CITATION.cff) for how to cite this version and [NOTICE.md](NOTICE.md) for credits and scope.
