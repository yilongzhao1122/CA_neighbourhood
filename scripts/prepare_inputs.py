"""Stage the named local assets without extracting or executing archived code."""

from argparse import ArgumentParser
from contextlib import ExitStack
from pathlib import Path
from shutil import copyfileobj
from zipfile import ZipFile
from inputs import FILES


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument(
        "--inputs", type=Path, required=True, help="New, empty local directory"
    )
    args = parser.parse_args()
    if args.inputs.exists() and any(args.inputs.iterdir()):
        parser.error(
            "Choose a new input directory. Existing files will be left in place."
        )
    with ExitStack() as stack:
        sources = {
            k: stack.enter_context(ZipFile(args.archives / k))
            for k in sorted({a for a, b in FILES.values()})
        }
        for name, member in FILES.values():
            sources[name].getinfo(member)
        for key, (name, member) in FILES.items():
            path = args.inputs / key
            path.parent.mkdir(exist_ok=True, parents=True)
            with sources[name].open(member) as src, path.open("xb") as target:
                copyfileobj(src, target)
    print(f"Staged {len(FILES)} local files from {len(sources)} archives.")


if __name__ == "__main__":
    main()
