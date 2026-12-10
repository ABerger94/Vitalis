"""Ingestion of real bibliographic and dataset metadata (milestone A7).

Fetches from Europe PMC (publication metadata + bibliographic identifiers) and NCBI GEO
(dataset series metadata) over HTTPS. The HTTP transport is injectable: production uses
:class:`UrllibTransport` (which honours the environment's HTTPS proxy and CA bundle);
tests pass a :class:`RecordingTransport` backed by captured fixtures, so the test suite
never touches the network.

Every fetch returns a :class:`RawFetch`: the exact bytes, their SHA-256, the URL and the
time, so the downstream record can prove where it came from. Nothing here proposes a
trusted claim; that is a separate, reviewed step (``claims.py``, A1 review).
"""

from __future__ import annotations

import json
import os
import urllib.request
from dataclasses import dataclass
from datetime import datetime
from typing import Protocol

from vitalis.domain.identifiers import utc_now
from vitalis.evidence.provenance import sha256_hex

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
#: A generic client identifier. Never put personal data (e.g. the user's email) here.
USER_AGENT = "vitalis-evidence-ingestion/1.0 (+https://example.org/vitalis)"


@dataclass(frozen=True)
class RawFetch:
    """The exact bytes of one response, with provenance to reproduce the request."""

    url: str
    raw: bytes
    sha256: str
    retrieved_at: datetime

    def json(self) -> object:
        return json.loads(self.raw.decode("utf-8"))


class Transport(Protocol):
    """Fetches the bytes at a URL. Implementations must not mutate global state."""

    def get(self, url: str) -> bytes: ...


class UrllibTransport:
    """Default transport: a plain HTTPS GET through the environment's proxy and CA
    bundle. Reads ``HTTPS_PROXY`` and the CA bundle path from the environment."""

    def __init__(self, *, timeout: float = 30.0, ca_bundle: str | None = None) -> None:
        self.timeout = timeout
        self.ca_bundle = (
            ca_bundle or os.environ.get("REQUESTS_CA_BUNDLE") or os.environ.get("SSL_CERT_FILE")
        )

    def get(self, url: str) -> bytes:
        import ssl

        if not url.lower().startswith("https://"):
            raise ValueError("only https URLs are fetched")
        ctx = ssl.create_default_context(cafile=self.ca_bundle) if self.ca_bundle else None
        proxy = os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy")
        opener = urllib.request.build_opener(
            urllib.request.ProxyHandler({"https": proxy} if proxy else {}),
            urllib.request.HTTPSHandler(context=ctx) if ctx else urllib.request.HTTPSHandler(),
        )
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with opener.open(req, timeout=self.timeout) as resp:
            return bytes(resp.read())


class RecordingTransport:
    """A transport backed by a fixed ``{url: bytes}`` map, for tests and replay."""

    def __init__(self, responses: dict[str, bytes]) -> None:
        self._responses = dict(responses)
        self.requested: list[str] = []

    def get(self, url: str) -> bytes:
        self.requested.append(url)
        if url not in self._responses:
            raise KeyError(f"no recorded response for {url}")
        return self._responses[url]


def _fetch(transport: Transport, url: str) -> RawFetch:
    raw = transport.get(url)
    return RawFetch(url=url, raw=raw, sha256=sha256_hex(raw), retrieved_at=utc_now())


def europepmc_url(ext_id: str, *, source: str = "MED") -> str:
    """The Europe PMC search URL for one external id (a PMID with source MED)."""
    query = f"EXT_ID:{ext_id}%20AND%20SRC:{source}"
    return f"{EUROPE_PMC}/search?query={query}&format=json&resultType=core"


def geo_series_url(gds_uid: str) -> str:
    """The NCBI GEO (gds) esummary URL for one dataset uid."""
    return f"{NCBI_EUTILS}/esummary.fcgi?db=gds&id={gds_uid}&retmode=json"


def fetch_europepmc(ext_id: str, *, transport: Transport, source: str = "MED") -> RawFetch:
    """Fetch the Europe PMC core record for a PMID (or other external id)."""
    return _fetch(transport, europepmc_url(ext_id, source=source))


def fetch_geo_series(gds_uid: str, *, transport: Transport) -> RawFetch:
    """Fetch the NCBI GEO series metadata for a gds uid (e.g. 200066664 for GSE66664)."""
    return _fetch(transport, geo_series_url(gds_uid))
