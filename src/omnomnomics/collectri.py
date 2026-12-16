"""Install the pinned OmniPath CollecTRI reference tables for differential analysis."""

import argparse
import hashlib
import os
from pathlib import Path
import sys
import tempfile
from urllib.request import urlopen


SOURCE = "https://static.omnipathdb.org/resources"
SNAPSHOTS = {
    "human": (9606, 2551921, "193e03a026fb80bcdaef2513fe93d40d83ff4e4309be83a2768292ee81269fe9"),
    "mouse": (10090, 1745957, "1840e605f0b827df8a53b3143a07fb1c8da32f5baf0a7311d070fadd3fdc6d8e"),
}


def reference_directory():
    override = os.environ.get("OMNOMNOMICS_COLLECTRI_DIR")
    if override:
        return Path(override).expanduser().resolve()
    data_home = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share")
    return (data_home / "omnomnomics" / "collectri").expanduser().resolve()


def install_reference(species, source_directory=None):
    taxon, size, checksum = SNAPSHOTS[species]
    filename = f"interactions_collectri_{taxon}.tsv.gz"
    url = f"{SOURCE}/{filename}"
    path = reference_directory() / checksum / filename

    def verified(contents):
        return len(contents) == size and hashlib.sha256(contents).hexdigest() == checksum

    if not path.is_file() or path.stat().st_size != size or not verified(path.read_bytes()):
        if source_directory is None:
            with urlopen(url, timeout=30) as response:
                if response.geturl() != url:
                    raise ValueError(f"Unexpected redirect for CollecTRI reference {url}")
                contents = response.read(size + 1)
        else:
            with (source_directory / filename).open("rb") as source:
                contents = source.read(size + 1)
        if not verified(contents):
            raise ValueError(f"Unexpected size or SHA-256 for {filename}; expected {size} bytes and {checksum}")
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
            temporary_path = Path(temporary.name)
            try:
                temporary.write(contents)
                temporary.close()
                temporary_path.replace(path)
            finally:
                temporary_path.unlink(missing_ok=True)

    return {"path": str(path), "url": url, "sha256": checksum}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="omnomnomics collectri", description=__doc__)
    parser.add_argument("action", choices=("install",))
    parser.add_argument("--species", choices=SNAPSHOTS, help="Install one species (default: both)")
    parser.add_argument("--source-directory", type=Path, help="Use previously downloaded official TSV.gz files")
    args = parser.parse_args(argv)
    for species in (args.species,) if args.species else SNAPSHOTS:
        try:
            reference = install_reference(species, args.source_directory)
        except (OSError, ValueError) as exc:
            parser.exit(1, f"CollecTRI {species}: {exc}\n")
        print(f"CollecTRI {species}: {reference['path']} (SHA-256 {reference['sha256']})", file=sys.stdout)


if __name__ == "__main__":
    main()
