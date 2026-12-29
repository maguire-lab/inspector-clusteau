"""HTTP access to the NCBI FTP site (served over HTTPS)."""

from __future__ import annotations

import gzip
import logging
import re
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

log = logging.getLogger(__name__)

_HREF = re.compile(r'href="([^"]+)"')


def make_session(retries: int = 5) -> requests.Session:
    """A session that retries transient failures and identifies itself."""
    session = requests.Session()
    retry = Retry(
        total=retries, connect=retries, read=retries,
        backoff_factor=1.0,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "HEAD"]),
    )
    session.mount("https://", HTTPAdapter(max_retries=retry, pool_maxsize=16))
    # A generic client name: nothing about the user or their machine.
    session.headers.update({"User-Agent": "inspector-clusteau"})
    return session


def list_dir(session: requests.Session, url: str) -> list[str]:
    """Entry names in an NCBI FTP directory listing."""
    response = session.get(url, timeout=120)
    response.raise_for_status()
    return [name for name in _HREF.findall(response.text)
            if not name.startswith(("/", "mailto:", "http"))]


def content_length(session: requests.Session, url: str) -> int:
    """Size of a remote file in bytes, or 0 if the server does not say."""
    try:
        head = session.head(url, timeout=120, allow_redirects=True)
        return int(head.headers.get("Content-Length", "0"))
    except (requests.RequestException, ValueError):
        return 0


def download(session: requests.Session, url: str, dest: Path,
             compress: bool = False) -> Path:
    """Stream a URL to `dest` atomically; `compress` gzips plain text en route."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_suffix(dest.suffix + ".part")
    try:
        with session.get(url, stream=True, timeout=900) as response:
            response.raise_for_status()

            open_dest = gzip.open if compress else open
            with open_dest(partial, "wb") as handle:
                for chunk in response.iter_content(chunk_size=1 << 20):
                    if chunk:
                        handle.write(chunk)
        partial.replace(dest)
    finally:
        partial.unlink(missing_ok=True)
    return dest
