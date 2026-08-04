#download_dbaasp.py

# download from dbaasp

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


BASE_URL = "https://dbaasp.org"

RAW_DIR = Path("data/raw/dbaasp")
PEPTIDE_DIR = RAW_DIR / "peptides"
METADATA_DIR = RAW_DIR / "metadata"

PAGE_SIZE = 100
REQUEST_DELAY_SECONDS = 0.15
TIMEOUT_SECONDS = 60


def create_session() -> requests.Session:
    """Create an HTTP session with automatic retries."""

    retry_strategy = Retry(
        total=5,
        connect=5,
        read=5,
        backoff_factor=1.0,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
    )

    adapter = HTTPAdapter(max_retries=retry_strategy)

    session = requests.Session()
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update({"Accept": "application/json"})

    return session


def get_json(
    session: requests.Session,
    endpoint: str,
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Send a GET request and return a JSON object."""

    url = f"{BASE_URL}{endpoint}"

    response = session.get(
        url,
        params=params,
        timeout=TIMEOUT_SECONDS,
    )
    response.raise_for_status()

    data = response.json()

    if not isinstance(data, dict):
        raise TypeError(
            f"Expected a JSON object from {url}, "
            f"received {type(data).__name__}."
        )

    return data


def save_json(data: dict[str, Any], path: Path) -> None:
    """Save JSON data to disk."""

    path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = path.with_suffix(".tmp")

    with temporary_path.open("w", encoding="utf-8") as file:
        json.dump(
            data,
            file,
            indent=2,
            ensure_ascii=False,
        )

    temporary_path.replace(path)


def fetch_peptide_page(
    session: requests.Session,
    limit: int,
    offset: int,
) -> dict[str, Any]:
    """Fetch one page containing peptide summary records."""

    return get_json(
        session,
        "/peptides",
        params={
            "limit": limit,
            "offset": offset,
        },
    )


def fetch_peptide_detail(
    session: requests.Session,
    peptide_id: int,
) -> dict[str, Any]:
    """Fetch the complete record for one peptide."""

    return get_json(
        session,
        f"/peptides/{peptide_id}",
    )


def download_peptide(
    session: requests.Session,
    peptide_id: int,
    dbaasp_id: str,
) -> bool:
    """
    Download one peptide.

    Returns True if downloaded and False if already present.
    """

    output_path = PEPTIDE_DIR / f"{dbaasp_id}.json"

    if output_path.exists():
        return False

    peptide = fetch_peptide_detail(
        session=session,
        peptide_id=peptide_id,
    )

    save_json(peptide, output_path)

    return True


def main() -> None:
    PEPTIDE_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)

    session = create_session()

    first_page = fetch_peptide_page(
        session=session,
        limit=PAGE_SIZE,
        offset=0,
    )

    total_count = first_page.get("totalCount")
    first_records = first_page.get("data", [])

    if not isinstance(total_count, int):
        raise ValueError(
            f"Unexpected totalCount returned by API: {total_count!r}"
        )

    print(f"Total peptides reported by DBAASP: {total_count}")
    print(f"Output directory: {PEPTIDE_DIR}")
    print()

    save_json(
        {
            "total_count": total_count,
            "page_size": PAGE_SIZE,
            "download_started_at": time.strftime(
                "%Y-%m-%d %H:%M:%S"
            ),
        },
        METADATA_DIR / "download_metadata.json",
    )

    downloaded = 0
    skipped = 0
    failed = 0

    for offset in range(0, total_count, PAGE_SIZE):
        if offset == 0:
            page = first_page
            records = first_records
        else:
            page = fetch_peptide_page(
                session=session,
                limit=PAGE_SIZE,
                offset=offset,
            )
            records = page.get("data", [])

        print(
            f"Page offset {offset}: "
            f"{len(records)} peptide records"
        )

        for record in records:
            peptide_id = record.get("id")
            dbaasp_id = record.get("dbaaspId")

            if not isinstance(peptide_id, int):
                print(
                    f"Skipping record with invalid peptide ID: "
                    f"{peptide_id!r}"
                )
                failed += 1
                continue

            if not isinstance(dbaasp_id, str) or not dbaasp_id:
                dbaasp_id = f"peptide_{peptide_id}"

            try:
                was_downloaded = download_peptide(
                    session=session,
                    peptide_id=peptide_id,
                    dbaasp_id=dbaasp_id,
                )

                if was_downloaded:
                    downloaded += 1
                else:
                    skipped += 1

            except (
                requests.RequestException,
                ValueError,
                TypeError,
                json.JSONDecodeError,
            ) as error:
                failed += 1

                print(
                    f"Failed: {dbaasp_id} "
                    f"(internal ID {peptide_id}): {error}"
                )

                continue

            processed = downloaded + skipped + failed

            if processed % 100 == 0:
                print(
                    f"Progress: {processed}/{total_count} | "
                    f"downloaded={downloaded}, "
                    f"skipped={skipped}, "
                    f"failed={failed}"
                )

            time.sleep(REQUEST_DELAY_SECONDS)

    print()
    print("Download finished")
    print(f"Downloaded: {downloaded}")
    print(f"Already present: {skipped}")
    print(f"Failed: {failed}")


if __name__ == "__main__":
    main()