"""Access the example datasets distributed with IsoCor.

The archive is generated from the repository's examples directory. It is
bundled with the installed package, so no download or Internet connection
is needed. Copying is explicit: installation and startup do not create or
modify a user's working examples.
"""

import argparse
from pathlib import Path, PurePosixPath
import shutil
from zipfile import ZipFile


def save_examples(directory):
    """Extract the packaged examples to a new folder in an existing directory.

    Returns the path of the new folder (IsoCor_examples, IsoCor_examples_2,
    etc.). Existing files are never replaced, and the original packaged
    examples remain untouched. Use the README in the extracted folder to
    choose an acquisition and look up its input files and reference results.
    """
    parent = Path(directory).expanduser().resolve()
    if not parent.is_dir():
        raise ValueError(f"Choose an existing folder: {parent}")
    archive = Path(__file__).parent / "data" / "IsoCor_examples.zip"
    with ZipFile(archive) as source:
        # The release archive contains relative paths prefixed by examples/.
        # Check that every regular file belongs to this tree before writing.
        items = []
        for member in source.infolist():
            parts = PurePosixPath(member.filename).parts
            if (not parts or parts[0] != "examples" or ".." in parts
                    or "\\" in member.filename or any(":" in p for p in parts)):
                raise ValueError("Invalid path in the bundled examples archive.")
            if not member.is_dir():
                if len(parts) < 2:
                    raise ValueError("Invalid file in the bundled examples archive.")
                items.append((member, Path(*parts[1:])))
        if not items:
            raise ValueError("The bundled examples archive is empty.")
        # Reserve a fresh directory atomically. Do not write to a folder
        # that could contain a previous correction or edited method.
        attempt = 1
        while True:
            name = "IsoCor_examples" if attempt == 1 else f"IsoCor_examples_{attempt}"
            destination = parent / name
            try:
                destination.mkdir()
                break
            except FileExistsError:
                attempt += 1
        try:
            for member, relative in items:
                path = destination / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                with source.open(member) as stream, path.open("xb") as target:
                    shutil.copyfileobj(stream, target)
        except Exception:
            # Remove only the new, incomplete copy, never an existing folder.
            shutil.rmtree(destination)
            raise
    return destination


def main():
    """Export the example collection from the command line."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory", nargs="?", default=".",
                        help="Existing destination folder (default: current folder).")
    args = parser.parse_args()
    try:
        path = save_examples(args.directory)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(path)


if __name__ == "__main__":
    main()
