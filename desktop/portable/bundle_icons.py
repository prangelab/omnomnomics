"""Add the Explorer icon and menu registration to existing portable archives."""

import argparse
import gzip
import hashlib
import io
from pathlib import Path
import shutil
import struct
import subprocess
import tarfile
import tempfile
import zipfile


HERE = Path(__file__).resolve().parent
ARTWORK = HERE.parent / "macos/assets/ExplorerIcon.png"
FAVICON = b'      shiny::tags$link(rel = "icon", type = "image/png", href = "explorer-launch/explorer-icon.png"),\n'
SCRIPT_TAG = b'      shiny::tags$script(src = "explorer-launch/browser.js")'


def icon_formats(work):
    images = {}
    for size in (16, 32, 48, 256):
        image = work / f"icon-{size}.png"
        subprocess.run(["/usr/bin/sips", "-z", str(size), str(size), str(ARTWORK), "--out", str(image)],
                       stdout=subprocess.DEVNULL, check=True)
        images[size] = image.read_bytes()
    directory = bytearray(struct.pack("<HHH", 0, 1, len(images)))
    offset = len(directory) + 16 * len(images)
    for size, data in images.items():
        dimension = size % 256
        directory.extend(struct.pack("<BBBBHHII", dimension, dimension, 0, 0, 1, 32, len(data), offset))
        offset += len(data)
    return images[256], bytes(directory) + b"".join(images.values())


def digest(stream):
    result = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        result.update(block)
    return result.hexdigest()


def contents(original_browser, original_readme, png, ico, windows):
    if original_browser.count(SCRIPT_TAG) != 1 or FAVICON in original_browser:
        raise ValueError("Expected the browser source from a portable archive without the favicon.")
    if windows:
        helper = "Add Explorer to Start Menu.cmd"
        starter = (HERE / "add-to-start-menu.cmd").read_bytes().replace(b"\n", b"\r\n")
        instructions = (
            "To add the icon to the Windows Start menu, double-click "
            f"**{helper}** after extracting.\n"
            "If you move the extracted folder, run it again to update the shortcut.\n"
        )
    else:
        helper = "Add Explorer to Applications Menu.sh"
        starter = (HERE / "add-to-applications-menu.sh").read_bytes()
        instructions = (
            "To add the icon to the Linux applications menu, run this once from the extracted folder:\n\n"
            f'```sh\n./"{helper}"\n```\n\n'
            "If you move the extracted folder, run it again to update the menu entry.\n"
        )
    files = {
        "app/browser.R": original_browser.replace(SCRIPT_TAG, FAVICON + SCRIPT_TAG),
        "app/install_menu.py": (HERE / "install_menu.py").read_bytes(),
        "app/web/explorer-icon.png": png,
        helper: starter,
        "README.md": original_readme.rstrip() + b"\n\n## Application icon\n\n" + instructions.encode("utf-8"),
    }
    if windows:
        files["app/web/explorer-icon.ico"] = ico
    return files


def add_zip_icons(source, target, root, png, ico):
    browser = f"{root}/app/browser.R"
    readme = f"{root}/README.md"
    with zipfile.ZipFile(source) as incoming:
        staged = contents(incoming.read(browser), incoming.read(readme), png, ico, windows=True)
        old = {item.filename: (item.CRC, item.file_size) for item in incoming.infolist()}
    changes = {f"{root}/{name}": data for name, data in staged.items()}
    if changes.keys() & old.keys() != {browser, readme}:
        raise ValueError("Archive already contains icon or menu files.")
    shutil.copyfile(source, target)
    for name, data in changes.items():
        path = target.parent / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    subprocess.run(["/usr/bin/zip", "-q", "-X", str(target), *changes], cwd=target.parent, check=True)
    with zipfile.ZipFile(target) as outgoing:
        actual = {item.filename: (item.CRC, item.file_size) for item in outgoing.infolist()}
        if (outgoing.testzip() is not None
                or actual.keys() != old.keys() | changes.keys()
                or any(old[name] != actual[name] for name in old.keys() - changes.keys())
                or any(outgoing.read(name) != data for name, data in changes.items())):
            raise ValueError("The Windows archive failed validation.")


def add_tar_icons(source, target, root, png, ico):
    browser = f"{root}/app/browser.R"
    readme = f"{root}/README.md"
    selected = {}
    with tarfile.open(source, "r|gz") as incoming:
        for item in incoming:
            if item.name in (browser, readme):
                selected[item.name] = incoming.extractfile(item).read()
                if len(selected) == 2:
                    break
    staged = contents(selected[browser], selected[readme], png, ico, windows=False)
    changes = {f"{root}/{name}": data for name, data in staged.items()}
    existing = {browser, readme}
    seen = set()
    with tarfile.open(source, "r|gz") as incoming, gzip.open(target, "wb", compresslevel=3) as compressed:
        with tarfile.open(fileobj=compressed, mode="w|", format=tarfile.PAX_FORMAT) as outgoing:
            for item in incoming:
                seen.add(item.name)
                if item.name in existing:
                    data = changes[item.name]
                    item.size = len(data)
                    outgoing.addfile(item, io.BytesIO(data))
                else:
                    outgoing.addfile(item, incoming.extractfile(item) if item.isfile() else None)
            if seen & changes.keys() != existing:
                raise ValueError("Archive already contains icon or menu files.")
            for name in sorted(changes.keys() - seen):
                item = tarfile.TarInfo(name)
                item.mode = 0o755 if name.endswith(".sh") else 0o644
                item.size = len(changes[name])
                outgoing.addfile(item, io.BytesIO(changes[name]))
    with tarfile.open(source, "r|gz") as incoming, tarfile.open(target, "r|gz") as outgoing:
        for before in incoming:
            after = outgoing.next()
            if after is None or (before.name, before.mode, before.type, before.linkname) != (
                    after.name, after.mode, after.type, after.linkname):
                raise ValueError(f"Package member changed: {before.name}")
            if before.name in changes:
                if outgoing.extractfile(after).read() != changes[before.name]:
                    raise ValueError(f"Incorrect payload: {after.name}")
            elif before.isfile():
                if digest(incoming.extractfile(before)) != digest(outgoing.extractfile(after)):
                    raise ValueError(f"Package member changed: {before.name}")
        added = set()
        while (item := outgoing.next()) is not None:
            if item.name not in changes.keys() - seen or outgoing.extractfile(item).read() != changes[item.name]:
                raise ValueError(f"Incorrect payload: {item.name}")
            if item.name.endswith(".sh") and not item.mode & 0o111:
                raise ValueError("The Linux menu setup is not executable.")
            added.add(item.name)
        if added != changes.keys() - seen:
            raise ValueError("Icon or menu files are missing.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    source = args.archive.resolve(strict=True)
    out = args.output_directory.resolve()
    out.mkdir(parents=True, exist_ok=True)
    target = out / source.name
    if target.exists():
        raise FileExistsError(target)
    with tempfile.TemporaryDirectory(dir=out) as directory:
        work = Path(directory)
        staged = work / source.name
        png, ico = icon_formats(work)
        if source.name.endswith("-win-64.zip"):
            add_zip_icons(source, staged, source.name.removesuffix(".zip"), png, ico)
        elif source.name.endswith("-linux-64.tar.gz"):
            add_tar_icons(source, staged, source.name.removesuffix(".tar.gz"), png, ico)
        else:
            raise ValueError("Expected a Windows x64 ZIP or Linux x64 tar.gz Explorer archive.")
        with staged.open("rb") as stream:
            checksum = digest(stream)
        staged.rename(target)
        target.with_name(target.name + ".sha256").write_text(f"{checksum}  {target.name}\n", encoding="ascii")
    print(target)


if __name__ == "__main__":
    main()
