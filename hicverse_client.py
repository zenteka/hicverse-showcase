"""A small, typed client for the HiCVerse REST API.

HiCVerse serves a harmonised atlas of human Hi-C maps (hg38, ICE-balanced,
cooltools observed/expected) through https://hicverse.unil.ch/api/v1.
Interactive docs: https://hicverse.unil.ch/api/docs

Usage
-----
>>> from hicverse_client import HiCVerse
>>> hv = HiCVerse()
>>> meta = hv.metadata()                                   # pandas DataFrame, one row per map
>>> ids = hv.samples(AtlasCellLineage="Lymphoid", DiseaseType="Healthy",
...                  min_cis_contacts=1e8)                 # list of AtlasIDs
>>> px = hv.region_slice("chr7", 49_850_000, 50_850_000, ids[:5])

Set ``HICVERSE_API`` to point the client at another deployment.
"""

from __future__ import annotations

import io
import os
import time
from pathlib import Path
from typing import Any, Iterable, Literal, Mapping, Sequence

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

__all__ = ["HiCVerse", "HiCVerseError", "EmbargoError"]

DEFAULT_API = "https://hicverse.unil.ch/api/v1"
USER_AGENT = "hicverse-showcase"

Resolution = Literal["10kbp", "50kbp", "100kbp"]

# Metadata fields accepted as group filters by the aggregate endpoints
# (compare_groups, promoter profile/heatmap, decay).
GROUP_FILTERS = (
    "AtlasCellLineage",
    "AtlasCellType",
    "AtlasTissue",
    "DiseaseType",
    "CancerType",
    "AtlasSampleType",
)


class HiCVerseError(RuntimeError):
    """An API call failed (4xx/5xx). Carries the status code and server message."""

    def __init__(self, status: int, url: str, detail: str):
        self.status, self.url, self.detail = status, url, detail
        super().__init__(f"HTTP {status} from {url}: {detail}")


class EmbargoError(HiCVerseError):
    """403 on file downloads: raw files are embargoed until the paper is published."""


def _detail(resp: requests.Response) -> str:
    try:
        body = resp.json()
        d = body.get("detail", body) if isinstance(body, dict) else body
        return str(d)[:2000]
    except ValueError:
        return resp.text[:2000]


# Retries for the proxy's plain-text 404 during a deploy window (not for API 404s,
# which carry a JSON "detail").
_GATEWAY_404_TRIES = 3
_GATEWAY_404_BACKOFF = 2.0


def _is_gateway_404(resp: requests.Response) -> bool:
    return (
        resp.status_code == 404
        and "json" not in resp.headers.get("Content-Type", "")
        and resp.text.strip() == "404 page not found"
    )


def _read_parquet(content: bytes, backend: str = "pandas"):
    if backend == "polars":
        import polars as pl

        return pl.read_parquet(io.BytesIO(content))
    return pd.read_parquet(io.BytesIO(content))


class HiCVerse:
    """Thin wrapper around the HiCVerse API.

    Every request goes through one ``requests.Session`` with a fixed user agent,
    a timeout and retries with exponential backoff on 429/5xx (idempotent
    methods only) and on the proxy's bare 404 seen while the API redeploys. ``calls`` counts the HTTP requests made, so a notebook can
    report its footprint on the server.
    """

    def __init__(
        self,
        base_url: str | None = None,
        timeout: float = 120.0,
        retries: int = 4,
        backoff: float = 1.5,
        api_key: str | None = None,
    ):
        self.base_url = (base_url or os.environ.get("HICVERSE_API") or DEFAULT_API).rstrip("/")
        self.timeout = timeout
        self.calls = 0
        self._meta: pd.DataFrame | None = None

        s = requests.Session()
        s.headers["User-Agent"] = USER_AGENT
        key = api_key or os.environ.get("HICVERSE_API_KEY")
        if key:
            s.headers["X-Api-Key"] = key
        retry = Retry(
            total=retries,
            backoff_factor=backoff,
            status_forcelist=(429, 502, 503, 504),
            allowed_methods=frozenset({"GET", "HEAD", "DELETE"}),
            respect_retry_after_header=True,
            raise_on_status=False,
        )
        s.mount("https://", HTTPAdapter(max_retries=retry))
        s.mount("http://", HTTPAdapter(max_retries=retry))
        self.session = s

    # ------------------------------------------------------------------ core
    def _request(self, method: str, path: str, **kw) -> requests.Response:
        url = f"{self.base_url}/{path.lstrip('/')}"
        kw.setdefault("timeout", self.timeout)
        for attempt in range(_GATEWAY_404_TRIES):
            self.calls += 1
            resp = self.session.request(method, url, **kw)
            if not _is_gateway_404(resp) or attempt == _GATEWAY_404_TRIES - 1:
                break
            # The reverse proxy answers a bare "404 page not found" while the API
            # container restarts during a deploy: wait briefly and try again.
            time.sleep(_GATEWAY_404_BACKOFF * 2**attempt)
            for f in kw.get("files") or {}:
                fh = kw["files"][f][1]
                if hasattr(fh, "seek"):
                    fh.seek(0)
        if resp.status_code == 403 and "/files/" in path:
            raise EmbargoError(
                403,
                url,
                "file downloads are under embargo until publication; "
                "use the query and export endpoints instead. " + _detail(resp),
            )
        if resp.status_code in (400, 422):
            # Bad request: the server explains which parameter or value it rejected
            # (and, for strict cohort endpoints, lists the accepted ones).
            raise HiCVerseError(resp.status_code, url, "rejected request: " + _detail(resp))
        if resp.status_code >= 400:
            raise HiCVerseError(resp.status_code, url, _detail(resp))
        return resp

    def get(self, path: str, params: Mapping[str, Any] | None = None, **kw) -> Any:
        """GET ``path`` and decode JSON."""
        return self._request("GET", path, params=_clean(params), **kw).json()

    # -------------------------------------------------------------- metadata
    def metadata(self, refresh: bool = False) -> pd.DataFrame:
        """The full sample table (one row per Hi-C map), cached per client."""
        if self._meta is None or refresh:
            self._meta = pd.DataFrame(self.get("metadata"))
        return self._meta.copy()

    def samples(
        self,
        min_cis_contacts: float | None = None,
        as_frame: bool = False,
        **filters: str | Iterable[str],
    ) -> list[str] | pd.DataFrame:
        """Select maps by any metadata column, filtering the metadata JSON client-side.

        Each keyword is a metadata column; the value is one value or a list of
        accepted values, e.g. ``samples(AtlasCellLineage="Lymphoid",
        Assay=["insituHi-C", "intactHi-C"], min_cis_contacts=1e8)``.

        Filtering is local, on the full table, so it accepts *any* metadata column
        and behaves the same on every deployment. Server-side alternative:
        ``GET /metadata/filter?AtlasCellLineage=...`` takes the full column names
        (AtlasCellLineage, AtlasCellType, AtlasTissue, DiseaseType, CancerType,
        AtlasSampleType, Assay, min_cis_contacts) and answers 400 on unknown
        parameters or values. Older deployments understood only the short names
        (cell_type, tissue, assay, disease) and silently ignored the rest.
        """
        m = self.metadata()
        for col, val in filters.items():
            if col not in m.columns:
                raise KeyError(f"unknown metadata column {col!r}")
            vals = [val] if isinstance(val, str) else list(val)
            m = m[m[col].isin(vals)]
        if min_cis_contacts:
            m = m[m["total_cis_contacts"] >= min_cis_contacts]
        return m.reset_index(drop=True) if as_frame else m["AtlasID"].tolist()

    # --------------------------------------------------------------- regions
    def region_slice(
        self,
        chrom: str,
        start: int,
        end: int,
        samples: Sequence[str],
        resolution: Resolution = "10kbp",
        columns: Literal["full", "lean"] = "lean",
    ) -> pd.DataFrame:
        """Per-sample pixels in a region (long format), fetched as Parquet."""
        r = self._request(
            "GET",
            "regions/regionSlice",
            params=dict(
                chrom=chrom,
                start=start,
                end=end,
                samples=",".join(samples),
                resolution=resolution,
                output="parquet",
                columns=columns,
            ),
        )
        return _read_parquet(r.content)

    def compare_groups(
        self,
        chrom: str,
        start: int,
        end: int,
        group_a: Mapping[str, str],
        group_b: Mapping[str, str],
        resolution: Resolution = "50kbp",
        value_col: Literal["oe", "balanced"] = "oe",
        min_cis_contacts: float | None = None,
        poll: float = 2.0,
        max_wait: float = 900.0,
    ) -> dict[str, Any]:
        """Median O/E (or balanced) matrices of two metadata-defined groups.

        ``group_a`` / ``group_b`` map filter names (see ``GROUP_FILTERS``) to
        values, e.g. ``{"AtlasCellLineage": "Lymphoid", "DiseaseType": "Healthy"}``.
        Runs as a server-side job (so a large group does not hit a gateway
        timeout) and returns the decoded response with ``group_a["frame"]`` /
        ``group_b["frame"]`` added as DataFrames.
        """
        params: dict[str, Any] = dict(
            chrom=chrom,
            start=start,
            end=end,
            resolution=resolution,
            value_col=value_col,
            min_cis_contacts=min_cis_contacts,
            job="true",
        )
        params.update(_suffix(group_a, "_A"))
        params.update(_suffix(group_b, "_B"))
        out = self._maybe_job(self._request("GET", "regions/compare_groups", params=_clean(params)),
                              poll, max_wait)
        for g in ("group_a", "group_b"):
            out[g]["frame"] = pd.DataFrame(out[g]["data"])
        return out

    # ------------------------------------------------------------- promoters
    def promoter_profile(
        self,
        gene: str,
        max_bin_distance: int = 100,
        min_cis_contacts: float | None = None,
        **filters: str,
    ) -> tuple[pd.DataFrame, dict[str, Any]]:
        """Group-median O/E from a gene's promoter bin to its neighbours (10 kb bins).

        Returns ``(profile_frame, response_without_data)``.
        """
        _check_filters(filters)
        body = self.get(
            "promoters/query_promoter_profile",
            dict(gene_id=gene, max_bin_distance=max_bin_distance,
                 min_cis_contacts=min_cis_contacts, **filters),
        )
        return pd.DataFrame(body.pop("data")), body

    def promoter_heatmap(
        self,
        gene: str,
        max_bin_distance: int = 50,
        min_cis_contacts: float | None = None,
        poll: float = 2.0,
        max_wait: float = 900.0,
        **filters: str,
    ) -> pd.DataFrame:
        """Per-sample O/E along a gene's promoter row (one row per sample and bin)."""
        _check_filters(filters)
        r = self._request(
            "GET",
            "promoters/query_promoter_heatmap",
            params=_clean(dict(gene_id=gene, max_bin_distance=max_bin_distance,
                               min_cis_contacts=min_cis_contacts, job="true", **filters)),
        )
        return pd.DataFrame(self._maybe_job(r, poll, max_wait)["data"])

    # ----------------------------------------------------------------- decay
    def decay(
        self,
        resolution: Resolution = "100kbp",
        atlas_ids: Sequence[str] | None = None,
        min_cis_contacts: float | None = None,
        chroms: Sequence[str] | None = None,
        per_sample: bool = True,
        log_bins: int = 10,
        output: Literal["json", "parquet"] = "json",
        **filters: str,
    ) -> Any:
        """Contact-probability decay P(s) and its local slopes, per sample or per group.

        ``output="parquet"`` returns the per-sample curves as one long DataFrame;
        ``output="json"`` returns the decoded JSON (curves, slopes and metadata).
        """
        _check_filters(filters)
        params = dict(
            resolution=resolution,
            atlas_ids=",".join(atlas_ids) if atlas_ids else None,
            min_cis_contacts=min_cis_contacts,
            chroms=",".join(chroms) if chroms else None,
            per_sample=str(per_sample).lower(),
            log_bins=log_bins,
            output=output,
            **filters,
        )
        r = self._request("GET", "contacts/decay", params=_clean(params))
        return _read_parquet(r.content) if output == "parquet" else r.json()

    # --------------------------------------------------------------- exports
    def export_region(
        self,
        chrom: str,
        start: int,
        end: int,
        atlas_ids: Sequence[str],
        resolution: Resolution = "10kbp",
        backend: str = "pandas",
        **wait_kw,
    ):
        """Submit a region pixel export, wait for it and return the Parquet table."""
        r = self._request(
            "POST",
            "exports/pixels/region",
            json=dict(atlas_ids=list(atlas_ids), chrom=chrom, start=start, end=end,
                      resolution=resolution),
        )
        return self._finish_export(r.json()["job_id"], backend=backend, **wait_kw)

    def export_loops(
        self,
        bedpe: str | Path,
        chrom: str,
        atlas_ids: Sequence[str],
        resolution: Resolution = "10kbp",
        backend: str = "pandas",
        **wait_kw,
    ):
        """Upload a BEDPE loop list (TSV, ≤1000 loops, one chromosome) and return the
        contacts at those bin pairs across ``atlas_ids`` as a table."""
        path = Path(bedpe)
        with path.open("rb") as fh:
            r = self._request(
                "POST",
                "exports/pixels/loops",
                files={"file": (path.name, fh, "text/tab-separated-values")},
                data=[("chrom", chrom), ("resolution", resolution)]
                + [("atlas_ids", a) for a in atlas_ids],
            )
        return self._finish_export(r.json()["job_id"], backend=backend, **wait_kw)

    def export_status(self, job_id: str) -> dict[str, Any]:
        return self.get(f"exports/pixels/{job_id}/status")

    def _finish_export(self, job_id: str, backend: str = "pandas", poll: float = 3.0,
                       max_wait: float = 1800.0):
        t0 = time.monotonic()
        delay = poll
        while True:
            st = self.export_status(job_id)
            status = st.get("status")
            if status == "success":
                break
            if status in ("failure", "revoked"):
                raise HiCVerseError(500, f"exports/pixels/{job_id}",
                                    st.get("error", f"export {status}"))
            if time.monotonic() - t0 > max_wait:
                raise TimeoutError(f"export {job_id} still {status} after {max_wait:.0f}s")
            time.sleep(delay)
            delay = min(delay * 1.5, 30.0)
        r = self._request("GET", f"exports/pixels/{job_id}/download")
        return _read_parquet(r.content, backend)

    # ------------------------------------------------------------------ jobs
    def _maybe_job(self, resp: requests.Response, poll: float, max_wait: float) -> dict:
        """Resolve a ``job=true`` response: 200 is a cached result, 202 a job to poll."""
        if resp.status_code != 202:
            return resp.json()
        job_id = resp.json()["job_id"]
        t0 = time.monotonic()
        delay = poll
        while True:
            st = self.get(f"jobs/{job_id}")
            status = st.get("status")
            if status == "done":
                return self.get(f"jobs/{job_id}/result")
            if status in ("failed", "cancelled"):
                raise HiCVerseError(500, f"jobs/{job_id}", st.get("error", status))
            if time.monotonic() - t0 > max_wait:
                raise TimeoutError(f"job {job_id} still {status} after {max_wait:.0f}s")
            time.sleep(delay)
            delay = min(delay * 1.5, 20.0)


# ---------------------------------------------------------------- helpers
def _clean(params: Mapping[str, Any] | None) -> dict[str, Any] | None:
    if params is None:
        return None
    return {k: v for k, v in params.items() if v is not None}


def _check_filters(filters: Mapping[str, Any]) -> None:
    bad = set(filters) - set(GROUP_FILTERS)
    if bad:
        raise KeyError(f"unsupported group filter(s) {sorted(bad)}; use {GROUP_FILTERS}")


def _suffix(group: Mapping[str, str], sfx: str) -> dict[str, str]:
    _check_filters(group)
    return {f"{k}{sfx}": v for k, v in group.items()}
