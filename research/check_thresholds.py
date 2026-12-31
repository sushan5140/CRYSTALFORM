"""Replay the optional M10 determinant calculation and check the API data."""
import json
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
here = Path(__file__).resolve().parent
folder = here/"thresholds"
raw = subprocess.check_output([sys.executable,"-B","finite.py"],cwd=folder)
if raw != (folder/"finite.json").read_bytes():
    raise RuntimeError("threshold replay differed from reference")
rows = json.loads(raw)
limits = json.loads((here.parent/"crystalform"/"limits.json").read_text())
assert len(limits)==4
assert [x["bins"] for x in limits] == [13,14,15,16]
for row in limits:
    candidates = [x for x in rows if x["bins"] == row["bins"]]
    v = min(candidates,key=lambda x:F(int(x["threshold"][1]),x["scale"]))
    assert v["edge"] == row["edge"]
    assert [F(row[x]) for x in ("lower","upper")] == [F(int(x),v["scale"]) for x in v["threshold"]]
    assert all(x==v or F(row["upper"])<F(int(x["threshold"][0]),x["scale"]) for x in candidates)
print("PASS 13–16, reference bytes and endpoint rational intervals")
print(sum(x["sign_tests"] for x in rows),"sign tests,",sum(x["pieces"] for x in rows),"terminal pieces")
