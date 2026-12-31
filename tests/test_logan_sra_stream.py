"""Opt-in LOGAN checks using actual run settings, SRA Toolkit and minimap2."""
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

PROVIDER = Path(__file__).resolve().parents[1] / "scripts/deepclust/providers/logan"
SETTINGS = os.environ.get("LOGAN_STREAM_SETTINGS")


@unittest.skipUnless(SETTINGS, "Set LOGAN_STREAM_SETTINGS to a live run's settings.json")
class AccessionStream(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(PROVIDER))
        try:
            import reassemble_profile
        finally:
            sys.path.pop(0)
        cls.core = reassemble_profile
        cls.cfg = json.loads(Path(SETTINGS).read_text())
        cls.job = Path(cls.cfg["output"])
        cls.mapping = json.loads((cls.job / "mapping_settings.json").read_text())

    def command(self):
        cmd = self.core.read_command(self.cfg, stream_accession=True)
        self.assertEqual(cmd, self.mapping["reads"])
        self.assertEqual(cmd[-2:], ["-Z", self.cfg["run"]])
        self.assertFalse(self.mapping["sra_disk_cache"])
        return cmd

    def stream(self, cmd):
        return self.core.read_stream(cmd, stream_accession=True, directory=self.job,
                                     quality=self.cfg.get("sra_quality"))

    def test_live_pair_pipe(self):
        cmd = self.command()
        cmd[-1:-1] = ["-X", "2"]
        with self.stream(cmd) as reader:
            output = subprocess.run(self.mapping["minimap2"], stdin=reader.stdout,
                                    capture_output=True, check=True, timeout=90)
        names = [line.split(b"\t", 1)[0].decode() for line in output.stdout.splitlines()
                 if not line.startswith(b"@") and not int(line.split(b"\t", 2)[1]) & 2304]
        self.assertEqual(names, [f"{self.cfg['run']}.{i}" for i in (1, 1, 2, 2)])
        self.assertFalse(list(self.job.glob(self.cfg["run"] + ".sra*")))

    def test_cache_settings_are_job_local(self):
        original = os.environ.get("NCBI_SETTINGS")
        cmd = self.command()
        cmd[-1:-1] = ["-X", "1"]
        with self.stream(cmd) as reader:
            env = (Path("/proc") / str(reader.pid) / "environ").read_bytes().split(b"\0")
            self.assertFalse(any(x.startswith(b"NCBI_TMP_CACHE=") for x in env))
            fd = next(x for x in env if x.startswith(b"NCBI_SETTINGS=")).split(b"/")[-1]
            cfg = Path("/proc/self/fd", fd.decode()).read_text()
            self.assertIn('/repository/user/main/public/cache-disabled = "true"', cfg)
            self.assertIn('/repository/user/main/public/cache-enabled = "false"', cfg)
            reader.communicate(timeout=60)
        self.assertEqual(self.cfg["read_source"], "accession")
        self.assertEqual(self.mapping["read_source"], "accession")
        self.assertFalse(self.cfg["sra_disk_cache"])
        self.assertFalse({"sra_path", "sra_md5", "sra_bytes", "locator"} & self.cfg.keys())
        self.assertEqual(os.environ.get("NCBI_SETTINGS"), original)

    def test_no_path_as_accession(self):
        cmd = self.command()
        cmd[-1] = str(self.job / (self.cfg["run"] + ".sra"))
        with self.assertRaisesRegex(ValueError, "Expected an SRA accession"):
            with self.stream(cmd):
                self.fail("Opened a local archive in streaming mode")

    def test_nonzero_reader_stops_pipeline(self):
        cmd = self.command()
        cmd[-1:-1] = ["--invalid-option-for-negative-test", "-X", "2"]
        with self.assertRaisesRegex(ValueError, "SRA stream .* failed with exit"):
            with self.stream(cmd) as reader:
                reader.communicate(timeout=60)
        self.assertFalse(list(self.job.glob(self.cfg["run"] + ".sra*")))


if __name__ == "__main__":
    unittest.main()
