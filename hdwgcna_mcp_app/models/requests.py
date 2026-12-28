from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


@dataclass(frozen=True)
class AnalysisRequest:
    analysis_type: str
    inputs: dict[str, Any] = field(default_factory=dict)
    parameters: dict[str, Any] = field(default_factory=dict)
    runtime: dict[str, Any] = field(default_factory=dict)
    confirmed: bool = False


@dataclass(frozen=True)
class NormalizedAnalysisRequest:
    analysis_type: str
    values: dict[str, Any]
    defaults_applied: dict[str, Any] = field(default_factory=dict)
    confirmed: bool = False
