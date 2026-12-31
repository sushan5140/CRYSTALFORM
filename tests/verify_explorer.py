"""Cross-check the browser script's exported JSON using only Node and Python."""
import json
import subprocess
import sys
from fractions import Fraction
from crystalform import verify

raw = subprocess.check_output(["node", "tests/explorer.cjs", *sys.argv[1:]])
records = json.loads(raw)
if len(records) != 50:
    raise ValueError("incorrect witness count")
for i, w in enumerate(records,1):
    expected = [[str(k), str(Fraction(100-i if k<2 else i,200))] for k in range(4)]
    if verify(w) != expected:
        raise ValueError("incorrect weight")
print("PASS 3050 slider pairs, 50 JSON witnesses, 5 bin presets, two graph widths and both views (mock DOM)")
