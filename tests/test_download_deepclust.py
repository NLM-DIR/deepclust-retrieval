import contextlib
from email.message import Message
import hashlib
import gzip
import io
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import sys
import subprocess
import tarfile
import tempfile
import threading
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import download_deepclust as dl


class DownloadTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.payload = b"DeepClust test sequence\n" * 1000
        cls.checksum = hashlib.md5(cls.payload).hexdigest()
        cls.manifest = (f"{cls.checksum}  data.zst\n" + "0" * 32 + "  data.faa\n").encode()
        cls.files = {"data.zst": cls.payload, "data.md5sum": cls.manifest}
        outer = cls

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass

            def do_HEAD(self):
                self.serve(True)

            def do_GET(self):
                self.serve(False)

            def serve(self, head):
                name = self.path.lstrip("/")
                if name == "index.html":
                    body = outer.index_body
                else:
                    body = outer.files[name]
                etag = '"' + hashlib.md5(body).hexdigest() + '"'
                if self.headers.get("If-Match", etag) != etag:
                    self.send_error(412)
                    return
                offset = 0
                if self.headers.get("Range") and not outer.ignore_range:
                    offset = int(self.headers["Range"].split("=")[1].split("-")[0])
                self.send_response(206 if offset else 200)
                self.send_header("ETag", etag)
                self.send_header("Content-Length", str(len(body) - offset))
                if offset:
                    self.send_header("Content-Range", f"bytes {offset}-{len(body)-1}/{len(body)}")
                self.end_headers()
                if not head:
                    outer.requests.append((name, offset))
                    if outer.truncate and name == "data.zst":
                        outer.truncate = False
                        self.wfile.write(body[offset:offset + 700])
                        self.close_connection = True
                    else:
                        try:
                            self.wfile.write(body[offset:])
                        except (BrokenPipeError, ConnectionResetError):
                            pass  # The client deliberately rejects invalid range responses.

        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.base = f"http://127.0.0.1:{cls.server.server_port}/"
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join()

    def setUp(self):
        dl.STOP.clear()
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.state = self.directory / ".deepclust-download"
        self.state.mkdir()
        type(self).requests = []
        type(self).truncate = False
        type(self).ignore_range = False
        type(self).index_body = b'<a href="data.zst">data</a><a href="data.md5sum">md5</a>'
        self.item = dl.metadata(self.base, "data.zst")

    def run_download(self, attempts=1, recheck=False):
        dl.download(self.base, self.directory, self.state, self.item, attempts, recheck)

    def seed_partial(self, data):
        (self.directory / "data.zst.part").write_bytes(data)
        dl.atomic_json(self.state / "data.zst.partial.json", self.item)

    def test_download_and_cached_skip(self):
        self.run_download()
        self.assertEqual((self.directory / "data.zst").read_bytes(), self.payload)
        self.assertFalse((self.directory / "data.zst.part").exists())
        self.run_download()
        self.run_download(recheck=True)
        self.assertEqual(self.requests, [("data.zst", 0)])

    def test_range_resume(self):
        self.seed_partial(self.payload[:103])
        self.run_download()
        self.assertEqual(self.requests, [("data.zst", 103)])
        self.assertEqual((self.directory / "data.zst").read_bytes(), self.payload)

    def test_truncated_response_can_resume(self):
        type(self).truncate = True
        with patch.object(dl, "BLOCK", 100):
            with self.assertRaises(OSError):
                self.run_download()
            partial_size = (self.directory / "data.zst.part").stat().st_size
            self.assertGreater(partial_size, 0)
            self.run_download()
        self.assertEqual(self.requests[-1], ("data.zst", partial_size))

    def test_ignored_range_does_not_append(self):
        self.seed_partial(self.payload[:103])
        type(self).ignore_range = True
        with self.assertRaisesRegex(RuntimeError, "did not honor"):
            self.run_download()
        self.assertEqual((self.directory / "data.zst.part").read_bytes(), self.payload[:103])

    def test_corrupt_managed_partial_restarts(self):
        self.seed_partial(b"x" * len(self.payload))
        with patch.object(dl.STOP, "wait"):
            self.run_download(attempts=2)
        self.assertEqual((self.directory / "data.zst").read_bytes(), self.payload)

    def test_bad_checksum_never_publishes(self):
        self.item["md5"] = "0" * 32
        with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
            self.run_download()
        self.assertFalse((self.directory / "data.zst").exists())

    def test_existing_corrupt_file_preserved(self):
        path = self.directory / "data.zst"
        path.write_bytes(b"x" * len(self.payload))
        with self.assertRaises(ValueError):
            self.run_download()
        self.assertEqual(path.read_bytes(), b"x" * len(self.payload))

    def test_unknown_partial_preserved(self):
        path = self.directory / "data.zst.part"
        path.write_bytes(b"existing")
        with self.assertRaisesRegex(RuntimeError, "no matching source"):
            self.run_download()
        self.assertEqual(path.read_bytes(), b"existing")

    def test_changed_etag_preserves_partial(self):
        self.item["etag"] = '"old-version"'
        self.seed_partial(self.payload[:103])
        with self.assertRaises(dl.urllib.error.HTTPError):
            self.run_download()
        self.assertEqual((self.directory / "data.zst.part").stat().st_size, 103)

    def test_dry_run_fetches_no_payload(self):
        with patch.object(dl, "BASE", self.base):
            self.assertEqual(dl.main([str(self.directory), "--dry-run"]), 0)
        self.assertNotIn("data.zst", [name for name, offset in self.requests])
        manifest = json.loads((self.state / "manifest.json").read_text())
        self.assertEqual(len(manifest["files"]), 2)
        self.assertEqual(manifest["total_bytes"], len(self.payload) + len(self.manifest))

    def test_complete_workflow(self):
        with patch.object(dl, "BASE", self.base):
            self.assertEqual(dl.main([str(self.directory)]), 0)
            self.assertEqual(dl.main([str(self.directory)]), 0)
        self.assertEqual((self.directory / "data.zst").read_bytes(), self.payload)
        self.assertEqual([name for name, offset in self.requests].count("data.zst"), 1)

    def test_object_metadata_checksums(self):
        cases = [
            ({"x-amz-meta-md5chksum": "1B2M2Y8AsgTpgAmY7PhCfg=="},
             "d41d8cd98f00b204e9800998ecf8427e"),
            ({"x-amz-meta-s3cmd-attrs": "uid:1/md5:" + self.checksum + "/mode:33188"},
             self.checksum),
            ({}, None),
        ]
        for extra_headers, expected in cases:
            headers = Message()
            headers["Content-Length"] = "0"
            headers["ETag"] = '"multipart-100"'
            for key, value in extra_headers.items():
                headers[key] = value
            response = type("Response", (), {"headers": headers})()
            with patch.object(dl, "request", return_value=contextlib.nullcontext(response)):
                self.assertEqual(dl.metadata(self.base, "data.zst")["md5"], expected)

    def test_index_rejects_external_and_parent_links(self):
        index = dl.Index()
        index.feed('<a href="../">parent</a><a href="https://example.com/a">external</a>'
                   '<a href="index.html">index</a><a href="data.zst">data</a>')
        self.assertEqual(index.names, {"data.zst"})

    def add_stream(self, name, data, split=False):
        pieces = [data[:len(data) // 2], data[len(data) // 2:]] if split else [data]
        items = []
        for index, piece in enumerate(pieces):
            part = f"{name}.{index:02d}" if split else name
            self.files[part] = piece
            self.addCleanup(self.files.pop, part, None)
            items.append(dl.metadata(self.base, part))
        return dl.extraction_groups(items)[0][0]

    def tar_stream(self, member_name="db/sequence.faa"):
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w") as archive:
            member = tarfile.TarInfo(member_name)
            member.size = len(self.payload)
            archive.addfile(member, io.BytesIO(self.payload))
        return subprocess.run(["zstd", "-q", "-c"], input=buffer.getvalue(),
                              capture_output=True, check=True).stdout

    def test_streaming_split_archive_and_skip(self):
        group = self.add_stream("bundle.tar.zst", self.tar_stream(), split=True)
        dl.extract_group(self.base, self.directory, self.state, group, 1)
        target = self.directory / "extracted/bundle/db/sequence.faa"
        self.assertEqual(target.read_bytes(), self.payload)
        for item in group["files"]:
            self.assertFalse((self.directory / item["name"]).exists())
        count = len(self.requests)
        dl.extract_group(self.base, self.directory, self.state, group, 1, recheck=True)
        self.assertEqual(len(self.requests), count)

    def test_streaming_gzip_output(self):
        group = self.add_stream("annotation.tsv.gz", gzip.compress(self.payload))
        dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertEqual((self.directory / "extracted/annotation.tsv/annotation.tsv").read_bytes(), self.payload)

    def test_streaming_network_failure_resumes_without_disk(self):
        type(self).truncate = True
        emitted = io.BytesIO()
        with patch.object(dl, "BLOCK", 100), patch.object(dl.STOP, "wait"):
            dl.stream_item(self.base, self.item, emitted.write, 2)
        self.assertEqual(emitted.getvalue(), self.payload)
        self.assertEqual(self.requests, [("data.zst", 0), ("data.zst", 700)])
        self.assertFalse((self.directory / "data.zst.part").exists())

    def test_streaming_checksum_failure_does_not_publish(self):
        group = self.add_stream("bundle.tar.zst", self.tar_stream(), split=True)
        group["files"][-1]["md5"] = "0" * 32
        with self.assertRaises(Exception):
            dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertFalse((self.directory / "extracted/bundle").exists())
        group["files"][-1] = dl.metadata(self.base, group["files"][-1]["name"])
        dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertEqual((self.directory / "extracted/bundle/db/sequence.faa").read_bytes(), self.payload)

    def test_streaming_rejects_tar_path_traversal(self):
        group = self.add_stream("unsafe.tar.zst", self.tar_stream("../../outside.faa"))
        with self.assertRaisesRegex(ValueError, "Unsafe archive path"):
            dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertFalse((self.directory / "outside.faa").exists())
        self.assertFalse((self.directory / "extracted/unsafe").exists())

    def test_streaming_consumes_existing_verified_parts(self):
        group = self.add_stream("bundle.tar.zst", self.tar_stream(), split=True)
        for item in group["files"]:
            dl.download(self.base, self.directory, self.state, item, 1)
        count = len(self.requests)
        dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertEqual(len(self.requests), count)
        self.assertFalse(any(self.directory.glob("bundle.tar.zst.*")))

    def test_streaming_consumer_failure_is_not_retried(self):
        calls = []
        def emit(chunk):
            calls.append(chunk)
            raise OSError("disk full")
        with self.assertRaises(dl.ConsumerError):
            dl.stream_item(self.base, self.item, emit, 3)
        self.assertEqual(len(calls), 1)

    def test_streaming_rejects_changed_extracted_files(self):
        group = self.add_stream("annotation.tsv.gz", gzip.compress(self.payload))
        dl.extract_group(self.base, self.directory, self.state, group, 1)
        target = self.directory / "extracted/annotation.tsv/annotation.tsv"
        target.write_bytes(b"changed")
        with self.assertRaisesRegex(RuntimeError, "unverified or changed"):
            dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertEqual(target.read_bytes(), b"changed")

    def test_streaming_missing_part_rejected(self):
        with self.assertRaisesRegex(ValueError, "Missing or inconsistently"):
            dl.extraction_groups([dict(self.item, name="bundle.tar.zst.00"),
                                  dict(self.item, name="bundle.tar.zst.02")])

    def test_streaming_decoder_failure_does_not_publish(self):
        compressed = bytearray(self.tar_stream())
        compressed[-1] ^= 1
        group = self.add_stream("broken.tar.zst", bytes(compressed))
        with self.assertRaises(Exception):
            dl.extract_group(self.base, self.directory, self.state, group, 1)
        self.assertFalse((self.directory / "extracted/broken").exists())
        self.assertFalse((self.state / "broken.tar.zst.extracted.json").exists())

    def test_complete_streaming_cli_workflow(self):
        group = self.add_stream("bundle.tar.zst", self.tar_stream(), split=True)
        names = [item["name"] for item in group["files"]] + ["data.md5sum"]
        type(self).index_body = "".join(f'<a href="{name}">{name}</a>' for name in names).encode()
        with patch.object(dl, "BASE", self.base):
            self.assertEqual(dl.main([str(self.directory), "--extract", "--dry-run"]), 0)
            self.assertFalse((self.directory / "extracted").exists())
            self.assertEqual(dl.main([str(self.directory), "--extract"]), 0)
            count = len([name for name, offset in self.requests if name.startswith("bundle")])
            self.assertEqual(dl.main([str(self.directory), "--extract", "--recheck"]), 0)
            self.assertEqual(len([name for name, offset in self.requests if name.startswith("bundle")]), count)
        self.assertEqual((self.directory / "extracted/bundle/db/sequence.faa").read_bytes(), self.payload)


if __name__ == "__main__":
    unittest.main()
