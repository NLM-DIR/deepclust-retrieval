#!/usr/bin/env python3
"""Download every file in the DeepClust HTTPS index (Python 3.9+, no packages)."""

import argparse
import base64
import concurrent.futures
import fcntl
import hashlib
import http.client
from html.parser import HTMLParser
import json
import os
from pathlib import Path
from pathlib import PurePosixPath
import re
import shutil
import signal
import subprocess
import sys
import tarfile
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

SETTINGS = json.loads((Path(__file__).resolve().parents[3] / "config/downloader.json").read_text())
BASE = SETTINGS["base_url"]
STOP = threading.Event()
PRINT_LOCK = threading.Lock()
BLOCK = SETTINGS["block_bytes"]


def log(message):
    with PRINT_LOCK:
        print(message, flush=True)


def atomic_json(path, value):
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w") as out:
        json.dump(value, out, indent=2, sort_keys=True)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())
    tmp.replace(path)


def read_json(path):
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def request(url, method="GET", headers=None):
    return urllib.request.urlopen(urllib.request.Request(
        url, method=method, headers={"Accept-Encoding": "identity",
                                    "User-Agent": "DeepClust-downloader/1.0",
                                    **(headers or {})}), timeout=SETTINGS["request_timeout_seconds"])


def retry(action, attempts):
    for attempt in range(attempts):
        if STOP.is_set():
            raise RuntimeError("Interrupted; rerun the same command to resume")
        try:
            return action()
        except (OSError, http.client.HTTPException, ValueError, RuntimeError) as exc:
            if attempt + 1 == attempts or STOP.is_set():
                raise
            delay = min(60, 2 ** attempt)
            log(f"Retry in {delay}s: {exc}")
            STOP.wait(delay)


class Index(HTMLParser):
    def __init__(self):
        super().__init__()
        self.names = set()

    def handle_starttag(self, tag, attrs):
        if tag != "a":
            return
        href = dict(attrs).get("href", "")
        # Only direct file links; never follow parent, external or script links.
        if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", href) and href != "index.html":
            self.names.add(href)


def metadata(base, name):
    with request(base + urllib.parse.quote(name), "HEAD") as response:
        h = response.headers
        size = int(h["Content-Length"])
        etag = h.get("ETag", "")
        md5 = None
        if h.get("x-amz-meta-md5chksum"):
            md5 = base64.b64decode(h["x-amz-meta-md5chksum"], validate=True).hex()
        attrs = re.search(r"(?:^|/)md5:([0-9a-fA-F]{32})(?:/|$)",
                          h.get("x-amz-meta-s3cmd-attrs", ""))
        if attrs:
            md5 = attrs.group(1).lower()
        if md5 is None and re.fullmatch(r'"[0-9a-fA-F]{32}"', etag):
            md5 = etag.strip('"').lower()
        if md5 is not None and not re.fullmatch(r"[0-9a-f]{32}", md5):
            raise ValueError(f"Invalid MD5 metadata: {name}")
        if not etag:
            raise ValueError(f"Missing ETag; cannot safely resume: {name}")
        return {"name": name, "size": size, "etag": etag, "md5": md5,
                "last_modified": h.get("Last-Modified")}


def fingerprint(path):
    st = path.stat()
    return [st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_ino]


def digest(path):
    md5 = hashlib.md5()
    sha256 = hashlib.sha256()
    if path.exists():
        with path.open("rb") as source:
            while True:
                if STOP.is_set():
                    raise RuntimeError("Interrupted while hashing")
                chunk = source.read(BLOCK)
                if not chunk:
                    break
                md5.update(chunk)
                sha256.update(chunk)
    return md5, sha256


def download(base, directory, state, item, attempts, recheck=False):
    name = item["name"]
    target = directory / name
    partial = directory / (name + ".part")
    progress = state / (name + ".partial.json")
    receipt = state / (name + ".verified.json")
    for path in (target, partial, progress, receipt):
        if path.is_symlink():
            raise RuntimeError(f"Refusing symbolic link: {path}")
    saved = read_json(receipt)
    if (not recheck and target.exists() and saved
            and saved.get("source") == item
            and saved.get("stat") == fingerprint(target)):
        log(f"Already verified: {name}")
        return

    def finish(path, md5, sha256):
        if path.stat().st_size != item["size"]:
            raise RuntimeError(f"Size mismatch: {name}")
        if item["md5"] and md5.hexdigest() != item["md5"]:
            raise ValueError(f"MD5 mismatch: {name}")
        if path != target:
            path.replace(target)
        atomic_json(receipt, {"source": item, "stat": fingerprint(target),
                              "md5": md5.hexdigest(), "sha256": sha256.hexdigest()})
        progress.unlink(missing_ok=True)
        log(f"Verified: {name}")

    if target.exists():
        # Do not silently overwrite a preexisting completed file.
        if target.stat().st_size == item["size"] and item["md5"]:
            finish(target, *digest(target))
            return
        if (target.stat().st_size == item["size"] and saved
                and saved.get("source") == item):
            md5, sha256 = digest(target)
            if sha256.hexdigest() == saved.get("sha256"):
                finish(target, md5, sha256)
                return
        raise RuntimeError(f"Existing file cannot be verified: {target}; move it aside first")

    if partial.exists() and read_json(progress) != item:
        raise RuntimeError(f"Partial file has no matching source metadata: {partial}; move it aside first")
    atomic_json(progress, item)

    def transfer():
        offset = partial.stat().st_size if partial.exists() else 0
        if offset > item["size"]:
            raise RuntimeError(f"Oversized partial file: {partial}")
        md5, sha256 = digest(partial)
        if offset == item["size"]:
            try:
                finish(partial, md5, sha256)
            except ValueError:
                partial.unlink()  # A corrupt managed partial must start again.
                raise
            return
        log(f"Downloading: {name} ({offset:,}/{item['size']:,} bytes)")
        headers = {"If-Match": item["etag"]}
        if offset:
            headers.update({"Range": f"bytes={offset}-", "If-Range": item["etag"]})
        with request(base + urllib.parse.quote(name), headers=headers) as response:
            if response.headers.get("ETag") != item["etag"]:
                raise RuntimeError(f"Source changed: {name}; rerun to refresh metadata")
            if offset:
                expected = f"bytes {offset}-{item['size'] - 1}/{item['size']}"
                if response.status != 206 or response.headers.get("Content-Range") != expected:
                    raise RuntimeError(f"Server did not honor resume range for {name}; partial preserved")
            elif response.status != 200:
                raise RuntimeError(f"Unexpected HTTP status {response.status}: {name}")
            if int(response.headers.get("Content-Length", -1)) != item["size"] - offset:
                raise RuntimeError(f"Unexpected response length: {name}")
            last_log = time.monotonic()
            with partial.open("ab") as out:
                while offset < item["size"]:
                    if STOP.is_set():
                        raise RuntimeError("Interrupted; partial download preserved")
                    chunk = response.read(min(BLOCK, item["size"] - offset))
                    if not chunk:
                        raise OSError(f"Truncated response: {name} at {offset:,} bytes")
                    out.write(chunk)
                    md5.update(chunk)
                    sha256.update(chunk)
                    offset += len(chunk)
                    if time.monotonic() - last_log >= 30:
                        log(f"Progress: {name}: {offset:,}/{item['size']:,} bytes")
                        last_log = time.monotonic()
                out.flush()
                os.fsync(out.fileno())
        try:
            finish(partial, md5, sha256)
        except ValueError:
            partial.unlink()
            raise

    retry(transfer, attempts)


def positive(value):
    result = int(value)
    if result < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return result


def extraction_groups(items):
    """Group split streams, checking that every numbered part is present."""
    groups = {}
    ancillary = []
    for item in items:
        name = item["name"]
        match = re.fullmatch(r"(.+\.zst)\.(\d+)", name)
        if match:
            root = match[1]
        elif name.endswith((".zst", ".gz")):
            root = name
        else:
            ancillary.append(item)
            continue
        groups.setdefault(root, []).append(item)
    result = []
    for root, parts in sorted(groups.items()):
        parts.sort(key=lambda p: p["name"])
        if parts[0]["name"] != root:
            numbers = [int(p["name"].rsplit(".", 1)[1]) for p in parts]
            widths = {len(p["name"].rsplit(".", 1)[1]) for p in parts}
            if len(widths) != 1 or numbers != list(range(len(parts))):
                raise ValueError(f"Missing or inconsistently numbered archive parts: {root}")
        elif len(parts) != 1:
            raise ValueError(f"Mixed split and unsplit archive: {root}")
        stem = re.sub(r"\.(?:zst|gz)$", "", root)
        is_tar = stem.endswith(".tar")
        key = stem[:-4] if is_tar else stem
        result.append({"name": root, "key": key, "tar": is_tar,
                       "codec": "zstd" if root.endswith(".zst") else "gzip", "files": parts})
    keys = [group["key"] for group in result]
    if len(keys) != len(set(keys)):
        raise ValueError("Archives have conflicting extraction directory names")
    return result, ancillary


class ConsumerError(Exception):
    """Consumer errors must never cause a network retry with a changed offset."""


def stream_item(base, item, emit, attempts):
    """Stream a remote object, resuming network failures within this process."""
    if not item["md5"]:
        raise RuntimeError(f"Streaming extraction requires an upstream MD5: {item['name']}")
    offset = 0
    md5 = hashlib.md5()

    def transfer():
        nonlocal offset
        headers = {"If-Match": item["etag"]}
        if offset:
            headers.update({"Range": f"bytes={offset}-", "If-Range": item["etag"]})
        with request(base + urllib.parse.quote(item["name"]), headers=headers) as response:
            expected_status = 206 if offset else 200
            if response.status != expected_status or response.headers.get("ETag") != item["etag"]:
                raise RuntimeError(f"Source changed or range ignored: {item['name']}")
            if offset and response.headers.get("Content-Range") != f"bytes {offset}-{item['size'] - 1}/{item['size']}":
                raise RuntimeError(f"Incorrect resume range: {item['name']}")
            if int(response.headers.get("Content-Length", -1)) != item["size"] - offset:
                raise RuntimeError(f"Incorrect response length: {item['name']}")
            last_log = time.monotonic()
            while offset < item["size"]:
                if STOP.is_set():
                    raise RuntimeError("Interrupted during streaming extraction")
                chunk = response.read(min(BLOCK, item["size"] - offset))
                if not chunk:
                    raise OSError(f"Truncated stream: {item['name']}")
                try:
                    emit(chunk)
                except Exception as exc:
                    raise ConsumerError(str(exc)) from exc
                md5.update(chunk)
                offset += len(chunk)
                if time.monotonic() - last_log >= 30:
                    log(f"Streaming: {item['name']}: {offset:,}/{item['size']:,} bytes")
                    last_log = time.monotonic()

    retry(transfer, attempts)
    if md5.hexdigest() != item["md5"]:
        raise ValueError(f"Stream MD5 mismatch: {item['name']}; current archive must restart")
    log(f"Stream verified: {item['name']}")


def extracted_valid(target, receipt, group, recheck):
    if not receipt or receipt.get("source") != group:
        return False
    for item in receipt["outputs"]:
        path = target / item["name"]
        if path.is_symlink() or not path.is_file() or fingerprint(path) != item["stat"]:
            return False
        if recheck and digest(path)[1].hexdigest() != item["sha256"]:
            return False
    return True


def extract_group(base, directory, state, group, attempts, recheck=False):
    """Decode to one staging directory, then rename it without copying data."""
    root = directory / "extracted"
    root.mkdir(exist_ok=True)
    key = group["key"]
    target = root / key
    stage = root / ("." + key + ".partial")
    receipt_path = state / (group["name"] + ".extracted.json")
    marker = state / (group["name"] + ".extracting.json")
    if any(path.is_symlink() for path in (root, target, stage, receipt_path, marker)):
        raise RuntimeError("Refusing symbolic link in extraction paths")
    if target.exists():
        if extracted_valid(target, read_json(receipt_path), group, recheck):
            log(f"Already extracted and verified: {group['name']}")
            return
        raise RuntimeError(f"Existing extraction is unverified or changed: {target}; move it aside first")
    if stage.exists():
        previous = read_json(marker)
        if not previous or previous.get("key") != key:
            raise RuntimeError(f"Unrecognized staging directory: {stage}; move it aside first")
        log(f"Restarting interrupted archive: {group['name']}; removing its incomplete output")
        shutil.rmtree(stage)
    atomic_json(marker, group)
    stage.mkdir()
    log(f"Extracting {group['name']} directly from the source (no compressed spool)")
    abort = threading.Event()
    errors = []
    outputs = []
    command = [group["codec"], "-dc"]
    with tempfile.TemporaryFile() as stderr:
        process = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=stderr)

        def emit(chunk):
            if abort.is_set() or STOP.is_set():
                raise RuntimeError("Extraction interrupted")
            process.stdin.write(chunk)

        def feed():
            try:
                for item in group["files"]:
                    local = directory / item["name"]
                    partial = directory / (item["name"] + ".part")
                    if local.exists() or partial.exists():
                        download(base, directory, state, item, attempts, recheck)
                        with local.open("rb") as source:
                            while True:
                                chunk = source.read(BLOCK)
                                if not chunk:
                                    break
                                emit(chunk)
                        local.unlink()
                        log(f"Consumed and removed verified compressed part: {item['name']}")
                    else:
                        stream_item(base, item, emit, attempts)
            except Exception as exc:
                errors.append(exc)
            finally:
                try:
                    process.stdin.close()
                except OSError:
                    pass

        feeder = threading.Thread(target=feed, daemon=True)
        feeder.start()

        def save_file(source, path, size=None):
            if path.exists():
                raise ValueError(f"Duplicate archive member: {path}")
            path.parent.mkdir(parents=True, exist_ok=True)
            sha256 = hashlib.sha256()
            written = 0
            with path.open("xb") as out:
                while True:
                    if STOP.is_set():
                        raise RuntimeError("Interrupted during extraction")
                    chunk = source.read(BLOCK)
                    if not chunk:
                        break
                    out.write(chunk)
                    sha256.update(chunk)
                    written += len(chunk)
                out.flush()
                os.fsync(out.fileno())
            if size is not None and written != size:
                raise ValueError(f"Incomplete extracted member: {path}")
            outputs.append({"name": str(path.relative_to(stage)), "stat": fingerprint(path),
                            "sha256": sha256.hexdigest()})

        try:
            if group["tar"]:
                with tarfile.open(fileobj=process.stdout, mode="r|") as archive:
                    for member in archive:
                        name = PurePosixPath(member.name)
                        if name.is_absolute() or ".." in name.parts:
                            raise ValueError(f"Unsafe archive path: {member.name}")
                        path = stage.joinpath(*name.parts)
                        if member.isdir():
                            path.mkdir(parents=True, exist_ok=True)
                        elif member.isfile():
                            with archive.extractfile(member) as source:
                                save_file(source, path, member.size)
                        else:
                            raise ValueError(f"Unsupported archive member (links/devices): {member.name}")
                # tarfile can stop at the tar terminator before the decoder has
                # checked its final frame checksum. Drain and check its exit.
                while process.stdout.read(BLOCK):
                    if STOP.is_set():
                        raise RuntimeError("Interrupted during extraction")
            else:
                save_file(process.stdout, stage / key)
            feeder.join()
            status = process.wait()
            if errors:
                raise errors[0]
            if status:
                stderr.seek(0)
                raise RuntimeError(f"{group['codec']} failed: {stderr.read(4096).decode(errors='replace')}")
            if not outputs:
                raise RuntimeError(f"Archive contains no regular files: {group['name']}")
        finally:
            abort.set()
            if process.poll() is None:
                process.terminate()
            process.stdout.close()
            feeder.join()
            process.wait()
    atomic_json(receipt_path, {"source": group, "outputs": outputs})
    stage.rename(target)
    marker.unlink(missing_ok=True)
    size = sum(item["stat"][0] for item in outputs)
    log(f"Extracted and verified: {target} ({size:,} bytes)")


def main(argv=None):
    global BASE, BLOCK, SETTINGS
    preliminary = argparse.ArgumentParser(add_help=False)
    preliminary.add_argument("--config", type=Path)
    selected, _ = preliminary.parse_known_args(argv)
    if selected.config:
        SETTINGS = {**SETTINGS, **json.loads(selected.config.read_text())}
        BASE, BLOCK = SETTINGS["base_url"], SETTINGS["block_bytes"]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, help="External downloader configuration overrides")
    parser.add_argument("db_directory", type=Path, help="destination for database files and download state")
    parser.add_argument("--dry-run", action="store_true", help="fetch metadata and write a manifest only")
    parser.add_argument("--jobs", type=positive, default=SETTINGS["jobs"], help="parallel transfers")
    parser.add_argument("--attempts", type=positive, default=SETTINGS["attempts"], help="attempts per request/file")
    parser.add_argument("--recheck", action="store_true", help="rehash completed downloads or extracted files")
    parser.add_argument("--extract", action="store_true",
                        help="stream and extract one archive at a time, keeping no new compressed copies")
    args = parser.parse_args(argv)
    directory = args.db_directory.expanduser().resolve()
    directory.mkdir(parents=True, exist_ok=True)
    state = directory / ".deepclust-download"
    state.mkdir(exist_ok=True)
    with (state / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"Another downloader is using {directory}")
        def fetch_index():
            with request(BASE + "index.html") as response:
                return response.read(8 * 1024 * 1024).decode("utf-8")
        html = retry(fetch_index, args.attempts)
        index = Index()
        index.feed(html)
        if not index.names:
            raise RuntimeError("No files found in the remote index")
        log(f"Inspecting {len(index.names)} files on the server ...")
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            items = list(pool.map(lambda name: retry(lambda: metadata(BASE, name), args.attempts),
                                  sorted(index.names)))
        # Also honor published manifests and detect conflicting source checksums.
        published = {}
        for item in items:
            if not item["name"].endswith(".md5sum"):
                continue
            def fetch_checksums():
                with request(BASE + item["name"], headers={"If-Match": item["etag"]}) as response:
                    data = response.read(2 * 1024 * 1024)
                if len(data) != item["size"] or (item["md5"] and hashlib.md5(data).hexdigest() != item["md5"]):
                    raise ValueError(f"Checksum manifest failed verification: {item['name']}")
                return data.decode("utf-8")
            for line in retry(fetch_checksums, args.attempts).splitlines():
                match = re.fullmatch(r"([0-9a-fA-F]{32}) [ *](.+)", line)
                if not match:
                    raise ValueError(f"Unexpected checksum entry: {line!r}")
                # Some manifests also describe the concatenated/decompressed
                # output, which is not a downloadable object in this listing.
                if match[2] not in index.names:
                    continue
                name, checksum = match[2], match[1].lower()
                if name in published and published[name] != checksum:
                    raise ValueError(f"Conflicting published MD5: {name}")
                published[name] = checksum
        for item in items:
            checksum = published.get(item["name"])
            if checksum:
                if item["md5"] and checksum != item["md5"]:
                    raise ValueError(f"Published/object MD5 disagree: {item['name']}")
                item["md5"] = checksum
        total = sum(item["size"] for item in items)
        remaining = sum(max(0, item["size"] - sum(
            p.stat().st_size for p in (directory / item["name"], directory / (item["name"] + ".part"))
            if p.is_file())) for item in items)
        free = shutil.disk_usage(directory).free
        atomic_json(state / "manifest.json", {"base_url": BASE, "files": items,
                                              "total_bytes": total})
        (state / "index.html").write_text(html)
        log(f"Files: {len(items)}; compressed total: {total:,} bytes ({total / 10**12:.3f} TB)")
        if args.extract:
            log(f"Free space: {free:,} bytes; extracted space requirement is not provided by source metadata")
        else:
            log(f"Remaining: {remaining:,} bytes; free space: {free:,} bytes")
        missing = [item["name"] for item in items if not item["md5"]]
        if missing:
            log(f"No upstream MD5 for {len(missing)} files: {', '.join(missing)}; using size, ETag, HTTPS and local SHA256")
        if args.extract:
            groups, ancillary = extraction_groups(items)
            unverified = [item["name"] for group in groups for item in group["files"] if not item["md5"]]
            if unverified:
                raise RuntimeError(f"Cannot stream without upstream MD5: {', '.join(unverified)}")
            atomic_json(state / "extraction-plan.json", groups)
            log(f"Streaming plan: {len(groups)} compressed streams, {len(ancillary)} ancillary files")
            log("New compressed data stays in memory; extracted total is unknown. No combined archive is created.")
            log("Completed archives are skipped on rerun; an interrupted archive restarts from its first part.")
        if args.dry_run:
            log(f"Dry run complete; manifest: {state / 'manifest.json'}; no database payloads downloaded")
            return 0
        if args.extract:
            for codec in {group["codec"] for group in groups}:
                if not shutil.which(codec):
                    raise RuntimeError(f"Streaming extraction requires {codec} on PATH")
            if free < 1024**3:
                raise RuntimeError("Streaming extraction requires at least 1 GiB initial free space")
            # Serial groups avoid accumulating compressed archives or concurrent
            # incomplete extraction trees. Metadata remains small and persistent.
            for item in ancillary:
                download(BASE, directory, state, item, args.attempts, args.recheck)
            for group in groups:
                extract_group(BASE, directory, state, group, args.attempts, args.recheck)
            log(f"All archives extracted and verified in {directory / 'extracted'}")
            return 0
        if remaining + 1024**3 > free:
            raise RuntimeError("Insufficient space (remaining download plus 1 GiB reserve required)")
        failures = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(download, BASE, directory, state, item,
                                   args.attempts, args.recheck): item["name"] for item in items}
            for future in concurrent.futures.as_completed(futures):
                try:
                    future.result()
                except Exception as exc:
                    failures.append(futures[future])
                    log(f"FAILED {futures[future]}: {exc}")
        if failures:
            raise RuntimeError(f"{len(failures)} files failed; rerun the same command to resume")
        log(f"All {len(items)} files downloaded and verified in {directory}")
        return 0


if __name__ == "__main__":
    def stop(signum, frame):
        STOP.set()
    signal.signal(signal.SIGINT, stop)
    signal.signal(signal.SIGTERM, stop)
    try:
        sys.exit(main())
    except Exception as exc:
        log(f"ERROR: {exc}")
        sys.exit(1)
