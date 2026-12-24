#!/usr/bin/env python3
"""
Resumable multi-threaded HTTP Range downloader for Arc Institute STATE
(arcinstitute/ST-SE-Replogle) single-cell .h5ad outputs via hf-mirror.com.

Features:
  - 16 worker threads, 4 MB Range chunks.
  - Pre-allocated target file + `<file>.done` chunk-index checkpoint (atomic flush).
  - Refreshes the hf-mirror.com -> Xet presigned redirect every 25 minutes and on
    any HTTP 403/410/timeout so 3600s presigned URL expiry never stalls a run.
  - Logs progress every ~200 MB with throughput (MB/s) and ETA.
  - Verifies exact Content-Length byte count and HDF5 magic header on completion.
"""
import argparse
import concurrent.futures
import os
import pathlib
import sys
import threading
import time
import urllib.error
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "data" / "state_replogle"
BASE_URL = "https://hf-mirror.com/arcinstitute/ST-SE-Replogle/resolve/main/fewshot"
CHUNK_SIZE = 4 * 1024 * 1024  # 4 MB
MAX_RETRIES = 8
REDIRECT_TTL_S = 25 * 60
HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"
USER_AGENT = "route1-state-downloader/1.0"


class RedirectResolver:
    """Thread-safe cache for hf-mirror.com -> presigned object URL."""

    def __init__(self, source_url: str, ttl_s: float = REDIRECT_TTL_S):
        self.source_url = source_url
        self.ttl_s = ttl_s
        self._lock = threading.Lock()
        self._resolved_url: str | None = None
        self._total_size: int | None = None
        self._resolved_at = 0.0

    def get(self, force_refresh: bool = False) -> tuple[str, int]:
        with self._lock:
            now = time.time()
            if (
                not force_refresh
                and self._resolved_url is not None
                and self._total_size is not None
                and (now - self._resolved_at) < self.ttl_s
            ):
                return self._resolved_url, self._total_size
            last_err: Exception | None = None
            for attempt in range(5):
                try:
                    req = urllib.request.Request(
                        self.source_url,
                        headers={"Range": "bytes=0-0", "User-Agent": USER_AGENT},
                    )
                    with urllib.request.urlopen(req, timeout=30) as resp:
                        resolved = resp.geturl()
                        cr = resp.headers.get("Content-Range", "")
                        if "/" in cr:
                            total = int(cr.rsplit("/", 1)[1].strip())
                        else:
                            cl = resp.headers.get("Content-Length")
                            if not cl:
                                raise RuntimeError(f"Missing Content-Range/Content-Length: {dict(resp.headers)}")
                            total = int(cl)
                        resp.read()
                    self._resolved_url = resolved
                    self._total_size = total
                    self._resolved_at = time.time()
                    return resolved, total
                except Exception as exc:  # noqa: BLE001
                    last_err = exc
                    time.sleep(min(2 ** attempt, 15))
            raise RuntimeError(f"Failed to resolve {self.source_url}: {last_err}")


def load_done(done_path: pathlib.Path) -> set[int]:
    if not done_path.exists():
        return set()
    done: set[int] = set()
    with done_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s.isdigit():
                done.add(int(s))
    return done


def verify_file(path: pathlib.Path, expected_size: int) -> None:
    actual = path.stat().st_size
    if actual != expected_size:
        raise RuntimeError(f"Size mismatch for {path}: got {actual}, expected {expected_size}")
    with path.open("rb") as fh:
        magic = fh.read(8)
    if magic != HDF5_MAGIC:
        raise RuntimeError(f"Invalid HDF5 magic header for {path}: {magic!r}")


def download_one(ds: str, fname: str, workers: int, out_dir: pathlib.Path) -> None:
    source_url = f"{BASE_URL}/{ds}/eval_best.ckpt/{fname}"
    dest = out_dir / ds / fname
    dest.parent.mkdir(parents=True, exist_ok=True)
    done_path = dest.with_suffix(dest.suffix + ".done")

    resolver = RedirectResolver(source_url)
    _, total_size = resolver.get(force_refresh=True)
    n_chunks = (total_size + CHUNK_SIZE - 1) // CHUNK_SIZE

    if dest.exists() and not done_path.exists() and dest.stat().st_size == total_size:
        try:
            verify_file(dest, total_size)
            print(f"[SKIP] {ds}/{fname} already complete ({total_size / 1e9:.3f} GB, valid HDF5)", flush=True)
            return
        except RuntimeError:
            pass

    if not dest.exists() or dest.stat().st_size != total_size:
        with dest.open("wb") as fh:
            fh.truncate(total_size)
        if done_path.exists():
            done_path.unlink()

    done = load_done(done_path)
    todo = [i for i in range(n_chunks) if i not in done]
    print(
        f"[START] {ds}/{fname} | {total_size / 1e9:.3f} GB | {n_chunks} chunks | "
        f"done={len(done)} todo={len(todo)} | workers={workers}",
        flush=True,
    )
    if not todo:
        verify_file(dest, total_size)
        done_path.unlink(missing_ok=True)
        print(f"[DONE] {ds}/{fname} verified ({total_size} bytes, valid HDF5)", flush=True)
        return

    fd = os.open(str(dest), os.O_RDWR)
    done_fh = done_path.open("a", encoding="utf-8")
    state_lock = threading.Lock()
    bytes_done_session = 0
    bytes_done_total = sum(
        min(CHUNK_SIZE, total_size - i * CHUNK_SIZE) for i in done
    )
    last_log_bytes = bytes_done_total
    t_start = time.time()

    def fetch_chunk(idx: int) -> None:
        nonlocal bytes_done_session, bytes_done_total, last_log_bytes
        start = idx * CHUNK_SIZE
        end = min(total_size, start + CHUNK_SIZE) - 1
        expected = end - start + 1
        force_refresh = False
        last_err: Exception | None = None
        for attempt in range(MAX_RETRIES):
            try:
                url, _ = resolver.get(force_refresh=force_refresh)
                force_refresh = False
                req = urllib.request.Request(
                    url,
                    headers={"Range": f"bytes={start}-{end}", "User-Agent": USER_AGENT},
                )
                with urllib.request.urlopen(req, timeout=60) as resp:
                    if resp.status not in (200, 206):
                        raise RuntimeError(f"Unexpected HTTP {resp.status}")
                    buf = bytearray()
                    while len(buf) < expected:
                        block = resp.read(min(262144, expected - len(buf)))
                        if not block:
                            break
                        buf.extend(block)
                if len(buf) != expected:
                    raise RuntimeError(f"Short read: {len(buf)}/{expected}")
                os.pwrite(fd, buf, start)
                with state_lock:
                    done_fh.write(f"{idx}\n")
                    done_fh.flush()
                    bytes_done_session += expected
                    bytes_done_total += expected
                    if bytes_done_total - last_log_bytes >= 200 * 1024 * 1024 or bytes_done_total == total_size:
                        elapsed = max(time.time() - t_start, 1e-3)
                        rate = bytes_done_session / elapsed
                        rem = max(total_size - bytes_done_total, 0)
                        eta_s = rem / max(rate, 1.0)
                        print(
                            f"  [{ds}/{fname}] {bytes_done_total / 1e9:.3f}/{total_size / 1e9:.3f} GB "
                            f"({100.0 * bytes_done_total / total_size:.1f}%) | "
                            f"{rate / 1e6:.2f} MB/s | ETA {eta_s / 60:.1f} min",
                            flush=True,
                        )
                        last_log_bytes = bytes_done_total
                return
            except urllib.error.HTTPError as exc:
                last_err = exc
                if exc.code in (403, 404, 410):
                    force_refresh = True
                time.sleep(min(2 ** attempt, 30))
            except Exception as exc:  # noqa: BLE001
                last_err = exc
                force_refresh = attempt >= 1
                time.sleep(min(2 ** attempt, 30))
        raise RuntimeError(f"Chunk {idx} ({start}-{end}) failed after {MAX_RETRIES} retries: {last_err}")

    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            futures = [ex.submit(fetch_chunk, i) for i in todo]
            for fut in concurrent.futures.as_completed(futures):
                fut.result()
    finally:
        done_fh.close()
        os.close(fd)

    verify_file(dest, total_size)
    done_path.unlink(missing_ok=True)
    elapsed = max(time.time() - t_start, 1e-3)
    print(
        f"[DONE] {ds}/{fname} verified ({total_size} bytes, valid HDF5) in {elapsed / 60:.2f} min "
        f"({bytes_done_session / elapsed / 1e6:.2f} MB/s avg)",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--screens", nargs="+", default=["k562", "rpe1"])
    parser.add_argument("--files", nargs="+", default=["adata_pred.h5ad", "adata_real.h5ad"])
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--out-dir", type=pathlib.Path, default=OUT_DIR)
    args = parser.parse_args()

    t0 = time.time()
    for ds in args.screens:
        for fname in args.files:
            download_one(ds, fname, workers=args.workers, out_dir=args.out_dir)
    print(f"[ALL DONE] {len(args.screens) * len(args.files)} files in {(time.time() - t0) / 60:.2f} min", flush=True)


if __name__ == "__main__":
    main()
