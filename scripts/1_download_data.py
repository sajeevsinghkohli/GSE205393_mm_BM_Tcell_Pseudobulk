#!/usr/bin/env python3
"""Download and validate the processed expression object and its author marker source.

This is a data-acquisition step only. It does not inspect sample annotations,
filter cells, run QC, aggregate counts, or perform differential expression.
The GEO deposit is one combined Seurat RDS, so it also contains non-target
human disease groups; these cannot be excluded at download time. The workbook
is the specific Supplementary Data 1 marker-signature source used downstream,
not a cell-barcode annotation file. No FASTQ, TCR, or other supplementary data
are fetched. Complete, checksum-matching local files are reused.

Requirements: Python 3.10+ standard library and Rscript with base R.
Run from any working directory with:
    python scripts/1_download_data.py
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from urllib.error import URLError
from urllib.request import Request, urlopen

# Source files and integrity checks for reproducible data acquisition
URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205393/"
    "suppl/GSE205393_sc_BM_T_humans.RDS.gz"
)
FILENAME = "GSE205393_sc_BM_T_humans.RDS.gz"
EXPECTED_BYTES = 713_838_245  # GEO HTTPS Content-Length checked 2026-12-03.
EXPECTED_SHA256 = "461ff1c6d5cf51f8f3b6402fe6d23d86845e413e670e89df1f2335d6e1504643"
SIGNATURE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-41562-6/"
    "MediaObjects/41467_2023_41562_MOESM5_ESM.xlsx"
)
SIGNATURE_FILENAME = "41467_2023_41562_MOESM5_ESM.xlsx"
SIGNATURE_SHA256 = "8b5ed5da6c2f05b88925d29af8cd19cafd15ac0f55126bad3567aaa7e34e3b80"
DEFAULT_DESTINATION = Path(__file__).resolve().parents[1] / "Data" / "raw"
MAX_RSS_BYTES = 4 * 1024**3  # leave at least 1 GiB under the project RAM ceiling

#Source metadata to ensure appropriate data/file type 
def remote_metadata(url: str) -> tuple[int, str]:
    """Return remote length and MIME type without downloading the body."""
    request = Request(url, method="HEAD", headers={"User-Agent": "GSE205393-reproducible-pipeline/1.0"})
    with urlopen(request, timeout=60) as response:
        length = response.headers.get("Content-Length")
        if response.status != 200 or length is None:
            raise RuntimeError("GEO did not provide a successful HEAD response with Content-Length")
        return int(length), response.headers.get_content_type()

#Hash files into chunks to avoid loading large downloads into memory
def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()

#Download necessary data from appropriate source 
def download(url: str, destination: Path, expected_bytes: int, expected_sha256: str) -> bool:
    """Stream to a temporary sibling and atomically install on full completion.

    Returns True if bytes were downloaded, False when a same-sized existing
    file was reused. A partial download is never named as the final file.
    """
    #Reuse an existing file only if size and check sum match 
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size == expected_bytes:
        if sha256_file(destination) == expected_sha256:
            return False
    if destination.exists():
        destination.unlink()
    #Download to temporary file so no incomplete transfer 
    temporary = destination.with_name(destination.name + ".part")
    if temporary.exists():
        temporary.unlink()
    #access necessary Geo data for subsequent downstream analysis 
    request = Request(url, headers={"User-Agent": "GSE205393-reproducible-pipeline/1.0"})
    received = 0
    try:
        with urlopen(request, timeout=120) as response, temporary.open("wb") as output:
            if response.status != 200:
                raise RuntimeError(f"Unexpected GEO download HTTP status: {response.status}")
            response_length = response.headers.get("Content-Length")
            if response_length is not None and int(response_length) != expected_bytes:
                raise RuntimeError("Download response Content-Length differs from GEO metadata")
            while True:
                block = response.read(8 * 1024 * 1024)
                if not block:
                    break
                output.write(block)
                received += len(block)
            output.flush()
            os.fsync(output.fileno())
        #Verify complete file transfer
        if received != expected_bytes:
            raise RuntimeError(f"Incomplete transfer: received {received:,} of {expected_bytes:,} bytes")
        observed_sha256 = sha256_file(temporary)
        if observed_sha256 != expected_sha256:
            raise RuntimeError(
                f"SHA-256 differs from the reviewed source checksum for {destination.name}; "
                f"observed {observed_sha256}. The complete candidate remains at {temporary} "
                "for manual integrity/readability investigation and was not installed."
            )
        temporary.replace(destination)
        return True
    except Exception as error:
        # Preserve a complete-size checksum-mismatch candidate so its observed
        # digest and source readability can be independently investigated.
        # Incomplete transfers and other failures are discarded.
        if not (temporary.exists() and temporary.stat().st_size == expected_bytes
                and "observed " in str(error) and "checksum" in str(error)):
            temporary.unlink(missing_ok=True)
        raise

#ensure gzip path for data is functioning appropriately 
def validate_gzip(path: Path) -> None:
    """Read the complete gzip stream, checking its trailer/CRC and truncation."""
    with gzip.open(path, "rb") as handle:
        while handle.read(8 * 1024 * 1024):
            pass

#Ensure the required xlsx file is present and available for downstream analysis 
def validate_xlsx(path: Path) -> None:
    """Validate the complete XLSX ZIP archive and required workbook parts."""
    with zipfile.ZipFile(path) as archive:
        bad_member = archive.testzip()
        if bad_member is not None:
            raise RuntimeError(f"Corrupt XLSX archive member: {bad_member}")
        required = {"[Content_Types].xml", "xl/workbook.xml", "xl/worksheets/sheet1.xml"}
        missing = required.difference(archive.namelist())
        if missing:
            raise RuntimeError(f"XLSX workbook is missing required parts: {sorted(missing)}")

#Ensure the appropriate memory amount is being used by the ongoing process
def current_rss_bytes(pid: int) -> int | None:
    """Read Linux VmRSS for the R process; return None if it has exited."""
    try:
        status = Path(f"/proc/{pid}/status").read_text(encoding="ascii")
    except FileNotFoundError:
        return None
    match = re.search(r"^VmRSS:\s+(\d+)\s+kB$", status, flags=re.MULTILINE)
    return int(match.group(1)) * 1024 if match else 0

#Use a separate R process to verify that the compressed object can be read 
def validate_rds(path: Path, rscript: str, max_rss_bytes: int, timeout: int) -> str:
    """Deserialize via base R while monitoring RSS; return a concise status."""
    r_code = r'''
args <- commandArgs(trailingOnly=TRUE)
obj <- readRDS(gzfile(args[[1]], open="rb"))
cat("RDS_READ_OK\n")
cat("RDS_CLASS:", paste(class(obj), collapse=","), "\n")
rm(obj)
invisible(gc())
'''
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False, encoding="utf-8") as temp:
        temp.write(r_code)
        r_script = Path(temp.name)
    try:
        process = subprocess.Popen(
            [rscript, str(r_script), str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        peak_rss = 0
        started = time.monotonic()
        while process.poll() is None:
            rss = current_rss_bytes(process.pid)
            if rss is not None:
                peak_rss = max(peak_rss, rss)
                if rss > max_rss_bytes:
                    process.kill()
                    out, err = process.communicate()
                    raise RuntimeError(
                        f"RDS read stopped at RSS limit ({peak_rss / 1024**3:.2f} GiB); "
                        "the file passed gzip validation but semantic readability is unconfirmed."
                    )
            if time.monotonic() - started > timeout:
                process.kill()
                out, err = process.communicate()
                raise RuntimeError(f"RDS read exceeded {timeout} seconds; stdout={out[-1000:]!r}; stderr={err[-1000:]!r}")
            time.sleep(1)
        out, err = process.communicate()
        if process.returncode != 0 or "RDS_READ_OK" not in out:
            raise RuntimeError(f"RDS deserialization failed (exit {process.returncode}); stderr={err[-2000:]!r}")
        class_line = next((line.strip() for line in out.splitlines() if line.startswith("RDS_CLASS:")), "RDS class not reported")
        return f"{class_line}; peak R RSS {peak_rss / 1024**3:.2f} GiB"
    finally:
        r_script.unlink(missing_ok=True)


def main() -> int:
    #allow paths and validation settings to be configured from the command line 
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, default=DEFAULT_DESTINATION,
                        help="directory for the one processed GEO RDS (default: project Data/raw)")
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable used for RDS validation")
    parser.add_argument("--timeout-seconds", type=int, default=1800,
                        help="maximum time for RDS readability validation (default: 1800)")
    parser.add_argument("--skip-rds-read-check", action="store_true",
                        help="check downloaded gzip integrity only; do not deserialize the RDS")
    args = parser.parse_args()
    #Confirm R is available 
    if shutil.which(args.rscript) is None and not Path(args.rscript).is_file():
        parser.error(f"Rscript executable not found: {args.rscript}")
    try:
        remote_bytes, mime_type = remote_metadata(URL) #confirm GEO matches appropriate source 
        if remote_bytes != EXPECTED_BYTES:
            raise RuntimeError(
                f"GEO file size changed: expected {EXPECTED_BYTES:,} bytes from reviewed listing, "
                f"current HEAD reports {remote_bytes:,}; refusing an unreviewed file change."
            )
        if mime_type not in {"application/x-gzip", "application/gzip", "application/octet-stream"}: #reject unexpected file formats 
            raise RuntimeError(f"Unexpected GEO MIME type: {mime_type}")

        destination = args.destination.expanduser().resolve() / FILENAME #download expression data or reuse local copy 
        did_download = download(URL, destination, remote_bytes, EXPECTED_SHA256)
        if destination.stat().st_size != remote_bytes: #confirm local copy contains expected number of bytes 
            raise RuntimeError("Final file size does not match GEO Content-Length")
        validate_gzip(destination) #check integrity of compressed file 
        checksum = sha256_file(destination)
        print(f"EXPRESSION_DOWNLOAD_STATUS={'downloaded' if did_download else 'checksum-matching file reused'}")
        print(f"SOURCE_URL={URL}")
        print(f"FILE={destination}")
        print(f"BYTES={destination.stat().st_size}")
        print(f"MIME_TYPE={mime_type}")
        print("FORMAT=GZIP-compressed R serialization (.RDS.gz; Seurat object)")
        print("GZIP_STREAM=complete; decompressed to EOF with CRC/trailer validated")
        print(f"SHA256={checksum}")
        if args.skip_rds_read_check: #Verify R can deserialize the object 
            print("RDS_READ=skipped by command-line option")
        else:
            print(f"RDS_READ={validate_rds(destination, args.rscript, MAX_RSS_BYTES, args.timeout_seconds)}")

        # The marker workbook is an explicit downstream input, so fetch only
        # this audited author file and validate it before QC uses it.
        signature_destination = args.destination.expanduser().resolve() / SIGNATURE_FILENAME
        signature_length, signature_mime = remote_metadata(SIGNATURE_URL)
        if signature_mime not in {"application/vnd.openxmlformats-officedocument.spreadsheetml.sheet", "application/octet-stream"}:
            raise RuntimeError(f"Unexpected marker workbook MIME type: {signature_mime}")
        signature_downloaded = download(
            SIGNATURE_URL, signature_destination, signature_length, SIGNATURE_SHA256
        ) #retrieve author marker workbook for subsequent annotation
        validate_xlsx(signature_destination)
        print(f"SIGNATURE_DOWNLOAD_STATUS={'downloaded' if signature_downloaded else 'checksum-matching file reused'}")
        print(f"SIGNATURE_SOURCE_URL={SIGNATURE_URL}")
        print(f"SIGNATURE_FILE={signature_destination}")
        print(f"SIGNATURE_BYTES={signature_destination.stat().st_size}")
        print(f"SIGNATURE_SHA256={sha256_file(signature_destination)}")
        print("SIGNATURE_FORMAT=XLSX workbook; complete ZIP CRC and required workbook parts validated")
        return 0
    except (OSError, URLError, RuntimeError, EOFError, gzip.BadGzipFile, zipfile.BadZipFile) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
