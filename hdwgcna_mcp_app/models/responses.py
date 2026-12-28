from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Literal


AnalysisStatus = Literal["needs_review", "completed", "failed"]


@dataclass(frozen=True)
class ReviewMetadata:
    missing_required: list[str] = field(default_factory=list)
    defaults_applied: dict[str, Any] = field(default_factory=dict)
    required_edits: list[str] = field(default_factory=list)
    confirmation_required: bool = False
    confirmation_summary: dict[str, Any] = field(default_factory=dict)

    @property
    def is_complete(self) -> bool:
        return not self.missing_required


@dataclass(frozen=True)
class AnalysisResponse:
    status: AnalysisStatus
    analysis_type: str
    executed: bool
    missing_required: list[str] = field(default_factory=list)
    defaults_applied: dict[str, Any] = field(default_factory=dict)
    required_edits: list[str] = field(default_factory=list)
    confirmation_required: bool = False
    confirmation_summary: dict[str, Any] = field(default_factory=dict)
    payload: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def needs_review(cls, analysis_type: str, review: ReviewMetadata) -> "AnalysisResponse":
        return cls(
            status="needs_review",
            analysis_type=analysis_type,
            executed=False,
            missing_required=review.missing_required,
            defaults_applied=review.defaults_applied,
            required_edits=review.required_edits,
            confirmation_required=review.confirmation_required,
            confirmation_summary=review.confirmation_summary,
        )

    @classmethod
    def completed(cls, analysis_type: str, payload: dict[str, Any]) -> "AnalysisResponse":
        return cls(status="completed", analysis_type=analysis_type, executed=True, payload=payload)

    def to_mcp_response(self) -> dict[str, Any]:
        return {
            "status": self.status,
            "analysis_type": self.analysis_type,
            "executed": self.executed,
            "missing_required": self.missing_required,
            "defaults_applied": self.defaults_applied,
            "required_edits": self.required_edits,
            "confirmation_required": self.confirmation_required,
            "confirmation_summary": self.confirmation_summary,
            **self.payload,
        }
