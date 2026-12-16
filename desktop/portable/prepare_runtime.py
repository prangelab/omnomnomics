"""Verify exact archives and write an offline Conda installation file."""

import argparse
from pathlib import Path
import shutil
import tempfile
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, ProxyHandler, build_opener

from build_bundle import REPO, digest, locked_packages


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def verified_archive(record, archives, opener):
    filename = Path(urlsplit(record["url"]).path).name
    archive = archives / filename
    if not archive.exists() and opener is not None:
        with tempfile.TemporaryDirectory(prefix=".download-", dir=archives) as directory:
            staged = Path(directory) / filename
            with opener.open(record["url"], timeout=180) as response, staged.open("xb") as sink:
                shutil.copyfileobj(response, sink)
            if digest(staged) != record["sha256"]:
                raise ValueError(f"Download did not match the reviewed SHA-256: {filename}")
            staged.rename(archive)
    if archive.is_symlink() or not archive.is_file() or digest(archive) != record["sha256"]:
        raise ValueError(f"Missing or mismatched reviewed archive: {filename}")
    return archive


def write_spec(records, archives, spec, opener):
    lines = ["@EXPLICIT"]
    for record in records:
        archive = verified_archive(record, archives, opener)
        lines.append(f"{archive.as_uri()}#{record['md5']}")
    with spec.open("x", encoding="ascii") as output:
        output.write("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", choices=("linux-64", "win-64"), required=True)
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument("--explicit", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing archives from the reviewed URLs")
    args = parser.parse_args()
    archives = args.archives.resolve()
    archives.mkdir(parents=True, exist_ok=True)
    inventory = REPO / "locks" / args.target / "omnomnomics-explorer.packages.json"
    records = locked_packages(inventory, args.target)
    opener = build_opener(ProxyHandler({}), NoRedirect()) if args.fetch else None
    write_spec(records, archives, args.explicit, opener)
    print(f"Verified {len(records)} archives for {args.target}.")


if __name__ == "__main__":
    main()
