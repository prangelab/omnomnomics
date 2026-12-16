import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import Mock, patch

from build_bundle import REPO, copy_runtime, locked_packages, omitted_runtime_files
from launcher import backend_command, backend_environment, wait_for_marker, wait_ready
from prepare_runtime import write_spec


class PortableRuntimeTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory(prefix="portable tests ")
        self.addCleanup(scratch.cleanup)
        self.scratch = Path(scratch.name)

    def test_platform_locks_match_explicit_sources(self):
        for target in ("linux-64", "win-64"):
            directory = REPO / "locks" / target
            records = locked_packages(directory / "omnomnomics-explorer.packages.json", target)
            sources = (directory / "omnomnomics-explorer.explicit.txt").read_text().splitlines()[2:]
            self.assertEqual(sources, [f"{item['url']}#{item['md5']}" for item in records])

    def test_build_only_omissions_preserve_files_owned_by_runtime_packages(self):
        metadata = self.scratch / "conda-meta"
        metadata.mkdir()
        (metadata / "gcc.json").write_text(json.dumps({"name": "gcc", "files": ["bin/gcc", "lib/common"]}))
        (metadata / "runtime.json").write_text(json.dumps({"name": "runtime", "files": ["lib/common", "lib/r-only"]}))
        self.assertEqual(omitted_runtime_files(self.scratch, {"gcc"}), {"bin/gcc"})

    def test_offline_spec_requires_verified_archive_and_preserves_its_path(self):
        name = "test-runtime-1-0.conda"
        archive = self.scratch / name
        spec = self.scratch / "offline.txt"
        record = {"url": f"https://conda.anaconda.org/conda-forge/noarch/{name}",
                  "sha256": hashlib.sha256(b"expected").hexdigest(), "md5": "md5"}
        archive.write_bytes(b"mismatch")
        with self.assertRaisesRegex(ValueError, "mismatched reviewed archive"):
            write_spec([record], self.scratch, spec, None)
        self.assertFalse(spec.exists())
        archive.write_bytes(b"expected")
        write_spec([record], self.scratch, spec, None)
        self.assertEqual(spec.read_text(), f"@EXPLICIT\n{archive.as_uri()}#md5\n")

    @unittest.skipIf(os.name == "nt", "Linux symlink behavior")
    def test_copied_runtime_survives_move_and_removal_of_the_build_prefix(self):
        prefix = self.scratch / "build prefix"
        prefix.mkdir()
        (prefix / "conda-meta").mkdir()
        (prefix / "runtime-binary").touch()
        (prefix / "alias").symlink_to(prefix / "runtime-binary")
        destination = self.scratch / "staging"
        copy_runtime(prefix.resolve(), destination, windows=False)
        shutil.rmtree(prefix)
        installed = self.scratch / "moved app/runtime"
        installed.parent.mkdir()
        destination.rename(installed)
        self.assertTrue((installed / "alias").is_file())
        self.assertEqual(os.readlink(installed / "alias"), "runtime-binary")
        self.assertFalse((installed / "conda-meta").exists())

    @unittest.skipIf(os.name == "nt", "Linux symlink behavior")
    def test_runtime_rejects_external_symlink(self):
        prefix = self.scratch / "prefix"
        prefix.mkdir()
        (prefix / "escape").symlink_to(self.scratch)
        with self.assertRaisesRegex(ValueError, "Unsupported runtime symlink: escape"):
            copy_runtime(prefix.resolve(), self.scratch / "staging", windows=False)


class BackendLauncherTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory(prefix="launcher tests ")
        self.addCleanup(scratch.cleanup)
        self.scratch = Path(scratch.name)
        self.process = Mock()
        self.process.poll.return_value = None

    def test_wait_accepts_only_loopback_with_valid_port(self):
        ready = self.scratch / "ready"
        ready.write_text("http://127.0.0.1:5321\n")
        self.assertEqual(wait_ready(self.process, ready), "http://127.0.0.1:5321/")
        for unsafe in ("http://127.0.0.2:5321/", "http://127.0.0.1:65536/", "http://127.0.0.1:5321/project"):
            with self.subTest(unsafe=unsafe):
                ready.write_text(unsafe)
                with self.assertRaisesRegex(RuntimeError, "invalid loopback"):
                    wait_ready(self.process, ready)

    def test_reports_early_backend_exit_and_missing_browser_connection(self):
        ready = self.scratch / "ready"
        self.process.poll.return_value = 41
        with self.assertRaisesRegex(RuntimeError, r"startup \(status 41\)"):
            wait_ready(self.process, ready)
        with self.assertRaisesRegex(RuntimeError, "timed out waiting for the browser connection"):
            wait_for_marker(self.process, self.scratch / "joined", 0, "the browser connection")

    def test_wait_reports_progress_only_until_marker_is_written(self):
        ready = self.scratch / "ready"
        progress = Mock(side_effect=lambda: ready.write_text("http://127.0.0.1:5321\n"))
        with patch("launcher.time.sleep"):
            self.assertEqual(wait_ready(self.process, ready, timeout=1, progress=progress), "http://127.0.0.1:5321/")
        progress.assert_called_once_with()

    def test_startup_wait_can_be_cancelled(self):
        with self.assertRaises(KeyboardInterrupt):
            wait_ready(self.process, self.scratch / "ready", timeout=1,
                       progress=Mock(side_effect=KeyboardInterrupt))

    def test_runtime_paths_with_spaces_and_isolated_r_environment(self):
        runtime = self.scratch / "bundle runtime"
        assets = self.scratch / "bundle assets"
        for windows, home, binary in (
            (False, runtime / "lib/R", "bin/exec/R"),
            (True, runtime / "Library/lib/R", "bin/x64/Rscript.exe"),
        ):
            executable = home / binary
            executable.parent.mkdir(parents=True)
            executable.touch()
            command, r_home = backend_command(runtime, assets, windows)
            self.assertEqual(command[0], str(executable))
            self.assertEqual(r_home, home)
            self.assertEqual(command[-1], str(assets))
            with patch.dict(os.environ, {"R_LIBS": "external-library", "R_PROFILE_USER": "external-profile"}):
                env = backend_environment(runtime, r_home, self.scratch, "token", "project dir", windows)
            self.assertNotIn("R_LIBS", env)
            self.assertNotIn("R_PROFILE_USER", env)
            self.assertEqual(env["R_HOME"], str(home))
            self.assertEqual(env["OMNOMNOMICS_BROWSER_PROJECT"], "project dir")


if __name__ == "__main__":
    unittest.main()
