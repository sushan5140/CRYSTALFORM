# Reproduction guide

Run in an extracted checkout. Core tests need Python 3.10+ only.

```sh
python -m unittest discover -v
python -m tests.verify_explorer
python -m tests.crosscheck
python -m tests.browser
python -B research/check_thresholds.py
```

The second command needs Node 18+ and exercises actual embedded JavaScript using a mock DOM. It checks all 3,050 share/shift combinations and passes 50 generated JSON records to Python. The third needs SciPy and NumPy. It uses a direct nonnegative mixture linear program on 150 seeded models at half-grid endpoints. A quarter grid includes the interior representatives needed by this suite. It tests both directions with absolute tolerance 1e−8. This is a separate implementation inside the project.

The fourth needs Playwright and its Chromium binary. It checks widths of 360, 768 and 1440 pixels plus download and replay. See the included CI workflow. The last command requires a C++ compiler named g++ and GMP development libraries including gmpxx. Allow up to three workers and keep assertions enabled. It verifies the M10 determinant suite output and the packaged enclosures. Results can be sensitive to runtime differences. The wheel only installs the core, CLI and numeric limits. Use the source archive for the full suite.

| Input | A hidden at half | B hidden at half |
|---|---|---|
| masking.json | Yes | No |
| original.json | No | No |
| narrow.json | No | No |
| third.json | No, cap is 1/3 | No |

For the original and narrow examples, each integer offset unit is half a physical model unit. The two negative results concern exact local equality. They do not distinguish the two other M10 asymptotic regimes.

A useful independent check is to reconstruct each recipe from the JSON using a different implementation. Return the exact line sums, model, version and command. If a control fails, include a minimal reproducible input.
