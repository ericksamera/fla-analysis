"""Command line: call genotypes for one .fsa file."""

import argparse
import json
import sys
from pathlib import Path

from pydantic import ValidationError

from fla_pipeline.config import MARKER_LIST, GlobalConfig, MarkerConfig
from fla_pipeline.config.checks import explain, marker_warnings
from fla_pipeline.pipeline import run_pipeline


def parse_marker_config(path: Path) -> list[MarkerConfig]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    markers = MARKER_LIST.validate_python(raw)
    for warning in marker_warnings(raw):
        print(f"[WARNING] {warning}", file=sys.stderr)
    return markers


def main() -> None:
    parser = argparse.ArgumentParser(description="Run FLA diploid pipeline.")
    parser.add_argument("file", type=Path, help="Path to the FSA file (.fsa)")
    parser.add_argument(
        "--markers", type=Path, required=True, help="Path to marker config (JSON)"
    )
    parser.add_argument(
        "--pool", default="", help="Only call markers of this pool (default: all)"
    )
    parser.add_argument("--output", type=Path, help="Write results here as JSON")
    args = parser.parse_args()

    if not args.file.exists():
        parser.error(f"FSA file not found: {args.file}")
    if not args.markers.exists():
        parser.error(f"Marker config not found: {args.markers}")
    try:
        markers = parse_marker_config(args.markers)
    except json.JSONDecodeError as error:
        parser.error(f"{args.markers} is not valid JSON: {error}")
    except ValidationError as error:
        parser.error(f"{args.markers} has unusable markers:\n{explain(error)}")

    output = run_pipeline(str(args.file), GlobalConfig(), markers, args.pool)
    if not output["fsa_data"]["smap"]:
        print(
            f"[WARNING] {args.file} could not be sized, so nothing can be called. "
            "Its size standard was not recognized.",
            file=sys.stderr,
        )
    result = json.dumps(output, indent=4)
    if args.output:
        args.output.write_text(result, encoding="utf-8")
        print(f"[✓] Output written to: {args.output}")
    else:
        print(result)


if __name__ == "__main__":
    main()
