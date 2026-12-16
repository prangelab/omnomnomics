"""Assemble the Explorer R runtime offline from an exact, existing Conda prefix."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from urllib.parse import urlparse


ENTRY = "lib/R/bin/exec/R"
TOOLS = Path("/usr/bin")
SYSTEM_PREFIXES = ("/usr/lib/", "/System/Library/")
CHANNEL = "https://conda.anaconda.org/conda-forge/"


def tool(name, *args):
    return subprocess.check_output([TOOLS / name, *args], text=True)


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_records(prefix):
    ownership = {}
    records = {}
    for record_path in (prefix / "conda-meta").glob("*.json"):
        record = json.loads(record_path.read_text())
        name = record["name"]
        records[name] = record
        for item in record["paths_data"]["paths"]:
            path = item["_path"]
            ownership.setdefault(path, []).append((name, item))
    return records, ownership


def parse_load_commands(path):
    output = tool("otool", "-arch", "arm64", "-l", path)
    dependencies = []
    rpaths = []
    library_id = None
    for command in re.split(r"^Load command \d+\n", output, flags=re.MULTILINE):
        kind = re.search(r"^\s*cmd (LC_\w+)$", command, flags=re.MULTILINE)
        if not kind:
            continue
        kind = kind[1]
        if kind == "LC_RPATH":
            rpaths.append(re.search(r"path (.+) \(offset \d+\)", command)[1])
        elif kind == "LC_ID_DYLIB":
            library_id = re.search(r"name (.+) \(offset \d+\)", command)[1]
        elif kind in {"LC_LOAD_DYLIB", "LC_LOAD_WEAK_DYLIB", "LC_REEXPORT_DYLIB",
                      "LC_LOAD_UPWARD_DYLIB", "LC_LAZY_LOAD_DYLIB"}:
            dependencies.append(re.search(r"name (.+) \(offset \d+\)", command)[1])
    if tool("lipo", "-archs", path).strip() != "arm64":
        raise ValueError(f"Expected arm64 Mach-O: {path}")
    return dependencies, rpaths, library_id


def local_dependency(prefix, source, name):
    if name.startswith(SYSTEM_PREFIXES):
        return None
    if name.startswith("@rpath/"):
        path = prefix / "lib" / name.removeprefix("@rpath/")
    elif name.startswith("@loader_path/"):
        path = source.parent / name.removeprefix("@loader_path/")
    elif name.startswith("/"):
        path = Path(name)
    else:
        raise ValueError(f"Unsupported install name {name} in {source}")
    destination = path.resolve(strict=True)
    if not destination.is_relative_to(prefix):
        raise ValueError(f"External dependency {destination} in {source}")
    return destination


def discover(prefix, packages, ownership):
    rdir = prefix / "lib/R"
    data = {}
    code = {}
    links = {}
    pending = [prefix / ENTRY, rdir / "modules/lapack.so"]
    trees = ["share", *[f"library/{p}" for p in packages]]
    candidates = [rdir / name for name in ("etc/Renviron", "etc/repositories", "COPYING", "SVN-REVISION")]
    for tree in trees:
        top = rdir / tree
        if not top.is_dir():
            raise ValueError(f"Missing R runtime tree: {top}")
        candidates.extend(path for path in top.rglob("*") if not path.is_dir())
    for original in candidates:
        relative = original.relative_to(rdir)
        path = original.resolve(strict=True)
        if not path.is_relative_to(prefix):
            raise ValueError(f"External resource: {original}")
        if path.suffix in {".so", ".dylib"}:
            pending.append(path)
            links[relative] = path
        else:
            data[relative] = path
    links[Path("modules/lapack.so")] = rdir / "modules/lapack.so"
    while pending:
        source = pending.pop().resolve(strict=True)
        if source in code:
            continue
        names, rpaths, library_id = parse_load_commands(source)
        dependencies = {name: local_dependency(prefix, source, name) for name in names}
        code[source] = (dependencies, rpaths, library_id)
        pending.extend(path for path in dependencies.values() if path is not None)
    if len({path.name for path in code}) != len(code):
        raise ValueError("Duplicate Mach-O basenames in runtime")
    sources = set(data.values()) | set(code)
    used = {owner(ownership, path.relative_to(prefix))[0] for path in sources}
    return data, code, links, sources, used


def provenance(records, used):
    result = []
    for name in sorted(used):
        record = records[name]
        url = record["url"]
        if not url.startswith(CHANNEL) or urlparse(url).path.split("/")[-2] not in {"osx-arm64", "noarch"}:
            raise ValueError(f"Unexpected source for {name}: {url}")
        if not re.fullmatch(r"[a-f0-9]{64}", record["sha256"]):
            raise ValueError(f"Missing archive SHA-256 for {name}")
        row = {key: record[key] for key in ("name", "version", "build", "url", "sha256", "license")}
        row["publisher"] = "conda-forge"
        result.append(row)
    return result


def owner(ownership, relative):
    members = ownership.get(str(relative), [])
    if len(members) != 1:
        raise ValueError(f"Expected one Conda owner for {relative}, found {len(members)}")
    return members[0]


def copy_verified(prefix, source, destination, ownership):
    _, entry = owner(ownership, source.relative_to(prefix))
    expected = entry.get("sha256_in_prefix") or entry.get("sha256")
    if not expected or checksum(source) != expected:
        raise ValueError(f"Installed file checksum differs: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)
    destination.chmod(0o644)


def stage(prefix, contents, data, code, links, lock, records, ownership):
    resources = contents / "Resources"
    rhome = resources / "R"
    frameworks = contents / "Frameworks"
    frameworks.mkdir()
    destinations = {source: frameworks / source.name for source in code}
    destinations[prefix / ENTRY] = contents / "MacOS/ExplorerR"
    for relative, source in sorted(data.items()):
        copy_verified(prefix, source, rhome / relative, ownership)
    for source, destination in sorted(destinations.items()):
        copy_verified(prefix, source, destination, ownership)
        destination.chmod(0o755)
    for source, (dependencies, rpaths, library_id) in sorted(code.items()):
        destination = destinations[source]
        changes = []
        for name, dependency in dependencies.items():
            if dependency is not None:
                relative = os.path.relpath(destinations[dependency], destination.parent)
                changes.extend(["-change", name, "@loader_path/" + relative])
        for rpath in dict.fromkeys(rpaths):
            changes.extend(["-delete_rpath", rpath])
        if library_id:
            changes.extend(["-id", "@rpath/" + destination.name])
        if changes:
            tool("install_name_tool", *changes, destination)
    for relative, source in links.items():
        location = rhome / relative
        location.parent.mkdir(parents=True, exist_ok=True)
        location.symlink_to(os.path.relpath(destinations[source], location.parent))

    licenses = resources / "Third Party Notices"
    licenses.mkdir()
    (licenses / "runtime-lock.json").write_text(json.dumps(lock, indent=2) + "\n")
    missing_archives = []
    missing_notices = []
    for record in lock["archives"]:
        name = record["name"]
        cached = records[name]
        extracted = Path(cached["extracted_package_dir"])
        archive = extracted.with_name(cached["fn"])
        if archive.is_file():
            if checksum(archive) != record["sha256"]:
                raise ValueError(f"Cached archive checksum differs: {archive.name}")
        else:
            missing_archives.append(cached["fn"])
        info = extracted / "info"
        target = licenses / name
        target.mkdir()
        source = info / "licenses"
        if source.is_dir():
            shutil.copytree(source, target / "licenses")
        elif name == "libfreetype6":
            supplementary = Path(__file__).with_name("licenses")
            shutil.copyfile(supplementary / "FreeType-2.14.3.txt", target / "FTL.txt")
            shutil.copyfile(rhome / "share/licenses/GPL-2", target / "GPL-2")
        elif name in {"libgcc", "libgfortran5"}:
            supplementary = Path(__file__).with_name("licenses")
            shutil.copyfile(supplementary / "GCC-Runtime-Library-Exception-3.1.txt", target / "COPYING.RUNTIME")
            shutil.copyfile(rhome / "share/licenses/GPL-3", target / "GPL-3")
        else:
            missing_notices.append(name)
            (target / "LICENSE-EXPRESSION").write_text(record["license"] + "\n")
        recipe = info / "recipe"
        if recipe.is_dir():
            shutil.copytree(recipe, target / "recipe")
        build_git = info / "git"
        if build_git.is_file():
            shutil.copyfile(build_git, target / "feedstock-revision.txt")
        about = info / "about.json"
        if about.is_file():
            values = json.loads(about.read_text())
            fields = ("home", "dev_url", "doc_url", "license", "license_family", "summary")
            (target / "about.json").write_text(json.dumps({k: values[k] for k in fields if k in values}, indent=2) + "\n")

    (licenses / "cached-archive-check.json").write_text(json.dumps({
        "verified": len(lock["archives"]) - len(missing_archives),
        "original_archive_absent": missing_archives,
        "package_cache_without_license_directory": missing_notices,
        "installed_runtime_files": "SHA-256 verified against Conda path records"
    }, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    choices = parser.add_mutually_exclusive_group(required=True)
    choices.add_argument("--inventory", type=Path)
    choices.add_argument("--contents", type=Path)
    parser.add_argument("--lock", type=Path, default=Path(__file__).with_name("runtime-osx-arm64.json"))
    args = parser.parse_args()
    prefix = args.prefix.resolve(strict=True)
    records, ownership = read_records(prefix)
    if args.inventory:
        script = Path(__file__).with_name("runtime_packages.R")
        selected = subprocess.check_output([prefix / "bin/Rscript", "--vanilla", script], text=True).splitlines()
    else:
        lock = json.loads(args.lock.read_text())
        selected = lock["r_packages"]
    data, code, links, sources, used = discover(prefix, selected, ownership)
    candidate = {"r_packages": selected, "archives": provenance(records, used)}
    if args.inventory:
        with args.inventory.open("x") as stream:
            json.dump(candidate, stream, indent=2)
            stream.write("\n")
    else:
        if candidate != lock:
            raise ValueError("Installed runtime dependency closure differs from the checked-in lock")
        stage(prefix, args.contents.resolve(strict=True), data, code, links, lock, records, ownership)
    print(f"{len(selected)} R packages, {len(sources)} source files, {len(code)} Mach-O files, {len(used)} archives")


if __name__ == "__main__":
    main()
