#download_dbaasp.py

# download from dbaasp

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import requests


BASE_URL = "https://dbaasp.org"
RAW_DIR = Path("data/raw/dbaasp")
TIMEOUT_SECONDS = 60


def get_json(
    endpoint: str,
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Perform one GET request against the DBAASP API."""
    url = f"{BASE_URL}{endpoint}"

    response = requests.get(
        url,
        params=params,
        headers={"Accept": "application/json"},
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
    """Save a JSON object without changing the raw content."""
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8") as file:
        json.dump(data, file, indent=2, ensure_ascii=False)

    print(f"Saved: {path}")


def fetch_peptide_page(
    limit: int = 3,
    offset: int = 0,
) -> dict[str, Any]:
    """Fetch a small page from the peptide search endpoint."""
    return get_json(
        "/peptides",
        params={
            "limit": limit,
            "offset": offset,
        },
    )


def fetch_peptide_detail(peptide_id: int) -> dict[str, Any]:
    """Fetch the complete PeptideView for one internal peptide ID."""
    return get_json(f"/peptides/{peptide_id}")


def main() -> None:
    search_result = fetch_peptide_page(limit=10, offset=0)

    save_json(
        search_result,
        RAW_DIR / "exploration" / "peptide_search_first_10.json",
    )

    records = search_result.get("data", [])

    if not records:
        raise RuntimeError("The API returned no peptide records.")

    for record in records:
        peptide_id = record.get("id")
        dbaasp_id = record.get("dbaaspId")

        if not isinstance(peptide_id, int):
            print(f"Skipping invalid peptide ID: {peptide_id!r}")
            continue

        peptide_detail = fetch_peptide_detail(peptide_id)

        output_name = dbaasp_id or f"peptide_{peptide_id}"

        save_json(
            peptide_detail,
            RAW_DIR / "exploration" / f"{output_name}.json",
        )

        target_activities = peptide_detail.get("targetActivities", [])
        toxicity_activities = peptide_detail.get(
            "hemoliticCytotoxicActivities",
            [],
        )


        print(
            f"{output_name}: "
            f"{len(target_activities)} target activities, "
            f"{len(toxicity_activities)} toxicity activities"
        )

        if toxicity_activities:
            print("\nFirst toxicity activity:")
            print(
                json.dumps(
                    toxicity_activities[0],
                    indent=2,
                    ensure_ascii=False,
            )
        )

        for activity in target_activities[:3]:
            target = activity.get("targetSpecies") or {}
            measure = activity.get("activityMeasureGroup") or {}
            unit = activity.get("unit") or {}

            print(
                {
                    "target": target.get("name"),
                    "measure": measure.get("name"),
                    "concentration": activity.get("concentration"),
                    "unit": unit.get("name"),
                    "reference": activity.get("reference"),
                }
            )


if __name__ == "__main__":
    main()