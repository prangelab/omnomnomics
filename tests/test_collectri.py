import hashlib
from io import BytesIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from omnomnomics import collectri


class CollecTRIReferenceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="collectri test ")
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name).resolve()
        self.data = b"reviewed snapshot"
        self.sha256 = hashlib.sha256(self.data).hexdigest()
        self.name = "interactions_collectri_10090.tsv.gz"
        self.url = f"{collectri.SOURCE}/{self.name}"
        self.cache = self.directory / "cache"
        self.output = self.cache / self.sha256 / self.name
        self.enterContext(patch.dict(collectri.SNAPSHOTS, {"mouse": (10090, len(self.data), self.sha256)}))
        self.enterContext(patch.dict(collectri.os.environ, {"OMNOMNOMICS_COLLECTRI_DIR": str(self.cache)}))

    def test_fetch_pinned_url_and_reuse_verified_cache(self):
        response = BytesIO(self.data)
        response.geturl = lambda: self.url
        with patch.object(collectri, "urlopen", return_value=response) as urlopen:
            expected = {"url": self.url, "path": str(self.output), "sha256": self.sha256}
            self.assertEqual(collectri.install_reference("mouse"), expected)
            self.assertEqual(collectri.install_reference("mouse"), expected)
            urlopen.assert_called_once_with(self.url, timeout=30)
            self.assertEqual(self.output.read_bytes(), self.data)
        self.assertEqual(list(self.output.parent.iterdir()), [self.output])

    def test_reject_bad_bytes_and_replace_corrupt_cache_using_offline_source(self):
        self.output.parent.mkdir(parents=True)
        self.output.write_bytes(b"corrupt")
        source = self.directory / self.name
        source.write_bytes(b"corrupt")
        with patch.object(collectri, "urlopen") as urlopen:
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                collectri.install_reference("mouse", self.directory)
            self.assertEqual(self.output.read_bytes(), b"corrupt")
            source.write_bytes(self.data)
            collectri.install_reference("mouse", self.directory)
            self.assertEqual(self.output.read_bytes(), self.data)
            urlopen.assert_not_called()
