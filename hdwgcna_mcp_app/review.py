from __future__ import annotations

from typing import Any

from hdwgcna_mcp_app.models import ReviewMetadata


def build_review_metadata(
    *,
    missing_required: list[str],
    defaults_applied: dict[str, Any],
    analysis_label: str,
) -> ReviewMetadata:
    required_edits = [f"Provide {field} before {analysis_label} execution can run." for field in missing_required]
    return ReviewMetadata(
        missing_required=missing_required,
        defaults_applied=defaults_applied,
        required_edits=required_edits,
    )


def build_confirmation_review(
    *,
    analysis_type: str,
    analysis_label: str,
    values: dict[str, Any],
    defaults_applied: dict[str, Any],
) -> ReviewMetadata:
    return ReviewMetadata(
        missing_required=[],
        defaults_applied=defaults_applied,
        required_edits=[
            f"Confirm the resolved {analysis_label} parameters with the user, then rerun with confirmed=true."
        ],
        confirmation_required=True,
        confirmation_summary={"analysis_type": analysis_type, "values": values},
    )
