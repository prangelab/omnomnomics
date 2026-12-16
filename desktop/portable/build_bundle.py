"""Assemble an Explorer candidate from a verified, platform-native Conda prefix."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
from urllib.parse import urlsplit


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ROOTS = {"python", "r-base", "r-shiny", "r-ggplot2", "r-pheatmap"}
LINUX_BUILD_PACKAGES = {
    "binutils_impl_linux-64", "gcc_impl_linux-64", "gfortran_impl_linux-64",
    "gxx_impl_linux-64", "kernel-headers_linux-64", "libgcc-devel_linux-64",
    "libstdcxx-devel_linux-64", "sysroot_linux-64",
}


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def locked_packages(lock, target):
    records = json.loads(lock.read_text(encoding="utf-8"))
    names = {record["name"] for record in records}
    if len(names) != len(records) or not ROOTS.issubset(names):
        raise ValueError("The reviewed runtime inventory is incomplete or contains duplicates.")
    for record in records:
        url = urlsplit(record["url"])
        if (url.scheme, url.netloc) != ("https", "conda.anaconda.org"):
            raise ValueError(f"Unexpected runtime package source for {record['name']}")
        if record["subdir"] not in (target, "noarch") or not url.path.startswith(
                f"/conda-forge/{record['subdir']}/") or not re.fullmatch(r"[a-f0-9]{64}", record["sha256"]):
            raise ValueError(f"Invalid target or checksum for {record['name']}")
    return records


def ship_provenance(records, archives, cache, distribution, build_packages):
    notices = distribution / "Third Party Notices"
    notices.mkdir()
    entries = []
    for record in records:
        filename = Path(urlsplit(record["url"]).path).name
        archive = archives / filename
        if not archive.is_file() or digest(archive) != record["sha256"]:
            raise ValueError(f"Missing or mismatched locked package archive: {filename}")
        stem = filename.removesuffix(".conda").removesuffix(".tar.bz2")
        info = cache / stem / "info"
        about = info / "about.json"
        if not about.is_file():
            raise ValueError(f"Missing extracted package provenance: {stem}")
        metadata = json.loads(about.read_text(encoding="utf-8"))
        entry = dict(record, license=metadata.get("license") or record.get("license"), home=metadata.get("home"),
                     source=metadata.get("dev_url") or metadata.get("home"),
                     build_only=record["name"] in build_packages)
        licenses = info / "licenses"
        if licenses.is_dir():
            shutil.copytree(licenses, notices / stem, symlinks=False)
        entries.append(entry)
    (notices / "runtime-packages.json").write_text(json.dumps(entries, indent=2) + "\n", encoding="utf-8")


def omitted_runtime_files(prefix, build_packages):
    if not build_packages:
        return set()
    build_files = set()
    runtime_files = set()
    for metadata in (prefix / "conda-meta").glob("*.json"):
        record = json.loads(metadata.read_text(encoding="utf-8"))
        files = build_files if record["name"] in build_packages else runtime_files
        files.update(record["files"])
    return build_files - runtime_files


def copy_runtime(prefix, destination, windows, omitted=frozenset()):
    for path in prefix.rglob("*"):
        relative = path.relative_to(prefix).as_posix()
        if not path.is_symlink() or relative in omitted:
            continue
        target = path.resolve()
        if windows or not target.is_relative_to(prefix) or target.relative_to(prefix).as_posix() in omitted:
            raise ValueError(f"Unsupported runtime symlink: {relative}")

    ignore_caches = shutil.ignore_patterns("conda-meta", "__pycache__", "*.pyc")

    def ignore(directory, names):
        relative = Path(directory).relative_to(prefix)
        return ignore_caches(directory, names) | {name for name in names if (relative / name).as_posix() in omitted}

    shutil.copytree(prefix, destination, symlinks=True, ignore=ignore)
    if not windows:
        for path in destination.rglob("*"):
            if path.is_symlink():
                link = Path(os.readlink(path))
                if link.is_absolute():
                    relative = link.resolve().relative_to(prefix)
                    path.unlink()
                    path.symlink_to(os.path.relpath(destination / relative, start=path.parent))


def stage_launcher(target, distribution, compiler):
    if target == "win-64":
        target_script = distribution / "Omnomnomics DE Explorer.cmd"
        source = (HERE / "launcher-windows.cmd").read_bytes()
        target_script.write_bytes(source.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
    else:
        binary = distribution / "Omnomnomics DE Explorer"
        subprocess.run([compiler, "-std=c11", "-D_POSIX_C_SOURCE=200809L", "-O2",
                        str(HERE / "launcher-linux.c"), "-o", str(binary)], check=True)
        binary.chmod(stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)


def build(args):
    systems = {"linux-64": "Linux", "win-64": "Windows"}
    if platform.system() != systems[args.target] or platform.machine().lower() not in ("amd64", "x86_64"):
        raise ValueError(f"Build {args.target} on a matching x86-64 system.")
    prefix = args.prefix.resolve(strict=True)
    cache = args.cache.resolve(strict=True)
    archives = args.archives.resolve(strict=True) if args.archives else cache
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    inventory = args.inventory or REPO / "locks" / args.target / "omnomnomics-explorer.packages.json"
    records = locked_packages(inventory, args.target)
    package = f"Omnomnomics-DE-Explorer-{args.target}"
    extension = ".zip" if args.target == "win-64" else ".tar.gz"
    final = output / f"{package}{extension}"
    if final.exists() or final.is_symlink():
        raise FileExistsError(f"Choose an output directory without {final.name}")
    subprocess.run([sys.executable, str(REPO / "scripts/release/verify_environment.py"),
                    "--prefix", str(prefix), "--packages", str(inventory)], check=True)

    with tempfile.TemporaryDirectory(prefix=".explorer-package-", dir=output) as temp:
        staging = Path(temp)
        distribution = staging / package
        distribution.mkdir()
        build_packages = LINUX_BUILD_PACKAGES if args.target == "linux-64" else set()
        ship_provenance(records, archives, cache, distribution, build_packages)
        copy_runtime(prefix, distribution / "runtime", args.target == "win-64",
                     omitted_runtime_files(prefix, build_packages))
        assets = distribution / "app"
        assets.mkdir()
        r_assets = REPO / "src/omnomnomics/workflow/R"
        for name in ("shiny_app", "de_shared"):
            shutil.copytree(r_assets / name, assets / name)
        shutil.copytree(HERE / "web", assets / "web")
        for name in ("launcher.py", "browser.R"):
            shutil.copy2(HERE / name, assets / name)
        shutil.copy2(REPO / "LICENSE", distribution / "LICENSE")
        shutil.copy2(HERE / "README.md", distribution / "README.md")
        stage_launcher(args.target, distribution, args.cc)
        if args.target == "win-64":
            archive = shutil.make_archive(str(staging / "candidate"), "zip", root_dir=staging, base_dir=package)
        else:
            archive = staging / "candidate.tar.gz"
            with tarfile.open(archive, "w:gz", compresslevel=3) as bundle:
                bundle.add(distribution, arcname=package)
        shutil.move(archive, final)
    (output / f"{final.name}.sha256").write_text(
        f"{digest(final)}  {final.name}\n", encoding="ascii", newline="\n"
    )
    print(final)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", choices=("linux-64", "win-64"), required=True)
    parser.add_argument("--prefix", type=Path, required=True, help="Fresh, verified Explorer build prefix")
    parser.add_argument("--cache", type=Path, required=True, help="Conda's extracted package cache")
    parser.add_argument("--archives", type=Path, help="Verified archives, if stored separately from the cache")
    parser.add_argument("--cc", default="cc", help="C compiler for the Linux launcher")
    parser.add_argument("--inventory", type=Path, help="Override the platform inventory with a reviewed inventory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args)


if __name__ == "__main__":
    main()
