"""M10 fixed Gaussian doublets, perfect bins. Strict comparisons only."""
import json
from pathlib import Path
from .core import number


def readings(share):
    """Return the smallest passing count in 13..16 or a scoped bound."""
    p = number(share)
    if not 0 < p <= number("1/2"):
        raise ValueError("expected 0 < share <= 1/2")
    rows = json.loads(Path(__file__).with_name("limits.json").read_text())
    for row in rows:
        if p > number(row["upper"]):
            return {"status":"at_most" if row["bins"]==13 else "minimum","bins":row["bins"]}
        if p > number(row["lower"]):
            return {"status":"boundary_uncertain","bins":row["bins"]}
    return {"status":"at_least","bins":17}
