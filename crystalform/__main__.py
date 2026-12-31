"""Command line entry point."""
import argparse
import json
from pathlib import Path
from . import analyze, readings, verify


def main():
    p = argparse.ArgumentParser(prog="crystalform")
    s = p.add_subparsers(dest="cmd",required=True)
    a = s.add_parser("analyze",help="compare two patterns in both directions")
    a.add_argument("model", type=Path)
    a.add_argument("--share",default="1/2")
    a.add_argument("--witness",type=Path, help="write first exact match to a new file")
    s.add_parser("verify",help="replay a witness").add_argument("file",type=Path)
    s.add_parser("readings",help="M10 doublet model only").add_argument("share")
    args = p.parse_args()
    try:
        if args.cmd == "verify":
            result = {"verified":True,"lines":verify(json.loads(args.file.read_text(encoding="utf8")))}
        elif args.cmd == "readings":
            result = readings(args.share)
        else:
            result = analyze(json.loads(args.model.read_text(encoding="utf8")),args.share)
            if args.witness:
                match = next((v["witness"] for v in result.values() if "witness" in v),None)
                if match is None:
                    p.error("no witness found, inspect analyze without --witness")
                with args.witness.open("x",encoding="utf8") as f:
                    json.dump(match,f,indent=2)
        print(json.dumps(result,indent=2))
    except (ValueError,KeyError,TypeError,OSError,AttributeError) as err:
        p.error(str(err))


if __name__ == "__main__":
    main()
