from __future__ import annotations

import json
import subprocess
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable


ProcessRunner = Callable[[Sequence[str], Path], object]


@dataclass(frozen=True)
class ExploreDatasetRequest:
    seurat_rds_path: Path
    output_dir: Path | None = None
    max_rows: int = 20
    max_unique_values: int = 50

    def __post_init__(self) -> None:
        object.__setattr__(self, "seurat_rds_path", Path(self.seurat_rds_path).expanduser().resolve())
        if self.output_dir is not None:
            object.__setattr__(self, "output_dir", Path(self.output_dir).expanduser().resolve())
        if self.max_rows < 1:
            raise ValueError("max_rows must be at least 1")
        if self.max_unique_values < 1:
            raise ValueError("max_unique_values must be at least 1")


@dataclass(frozen=True)
class ExploreDatasetResult:
    script_path: Path
    result_json_path: Path
    command: list[str]
    payload: dict[str, Any] = field(default_factory=dict)

    def to_mcp_response(self) -> dict[str, Any]:
        return {
            "script_path": str(self.script_path),
            "result_json_path": str(self.result_json_path),
            "command": self.command,
            **self.payload,
        }


class ExploreDatasetRunner:
    def __init__(self, process_runner: ProcessRunner | None = None) -> None:
        self._process_runner = process_runner or _run_process

    def run(self, request: ExploreDatasetRequest) -> ExploreDatasetResult:
        if not request.seurat_rds_path.exists():
            raise FileNotFoundError(f"Seurat RDS file does not exist: {request.seurat_rds_path}")

        output_dir = request.output_dir or request.seurat_rds_path.parent / "dataset_exploration"
        output_dir.mkdir(parents=True, exist_ok=True)
        script_path = output_dir / "explore_dataset.R"
        result_json_path = output_dir / "dataset_exploration.json"
        script_path.write_text(render_explore_dataset_script(request, result_json_path), encoding="utf-8")

        command = ["Rscript", str(script_path)]
        self._process_runner(command, output_dir)

        if not result_json_path.exists():
            raise RuntimeError(f"Dataset exploration completed without result JSON: {result_json_path}")

        return ExploreDatasetResult(
            script_path=script_path,
            result_json_path=result_json_path,
            command=command,
            payload=json.loads(result_json_path.read_text(encoding="utf-8")),
        )


def render_explore_dataset_script(request: ExploreDatasetRequest, result_json_path: Path) -> str:
    return "\n".join(
        [
            "suppressPackageStartupMessages({",
            "  library(Seurat)",
            "  library(jsonlite)",
            "})",
            "",
            f"seurat_rds_path <- {_r_string(str(request.seurat_rds_path))}",
            f"result_json_path <- {_r_string(str(result_json_path))}",
            f"max_rows <- {request.max_rows}",
            f"max_unique_values <- {request.max_unique_values}",
            "",
            "seurat_obj <- readRDS(seurat_rds_path)",
            "metadata <- seurat_obj@meta.data",
            "metadata_head <- head(seurat_obj@meta.data, max_rows)",
            "metadata_colnames <- colnames(seurat_obj@meta.data)",
            "metadata_column_classes <- as.list(vapply(metadata, function(x) paste(class(x), collapse = '/'), character(1)))",
            "unique_values <- lapply(metadata, function(column) {",
            "  values <- unique(as.character(column))",
            "  values <- values[!is.na(values)]",
            "  head(sort(values), max_unique_values)",
            "})",
            "unique_value_counts <- as.list(vapply(unique_values, length, integer(1)))",
            "object_attributes <- attributes(seurat_obj)",
            "attribute_summary <- list(",
            "  names = names(object_attributes),",
            "  class = class(seurat_obj)",
            ")",
            "assays <- tryCatch(names(seurat_obj@assays), error = function(e) character())",
            "reductions <- tryCatch(names(seurat_obj@reductions), error = function(e) character())",
            "active_ident <- tryCatch(as.character(levels(Idents(seurat_obj))), error = function(e) character())",
            "dims <- tryCatch(dim(seurat_obj), error = function(e) c(NA_integer_, NA_integer_))",
            "payload <- list(",
            "  object_class = class(seurat_obj),",
            "  dimensions = list(features = dims[[1]], cells = dims[[2]]),",
            "  assays = assays,",
            "  reductions = reductions,",
            "  active_ident_levels = active_ident,",
            "  metadata_colnames = metadata_colnames,",
            "  metadata_column_classes = metadata_column_classes,",
            "  metadata_head = metadata_head,",
            "  unique_values = unique_values,",
            "  unique_value_counts = unique_value_counts,",
            "  attributes = attribute_summary",
            ")",
            "write_json(payload, result_json_path, auto_unbox = TRUE, pretty = TRUE, null = 'null')",
            "",
        ]
    )


def _run_process(command: Sequence[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(list(command), cwd=cwd, check=True, text=True, capture_output=True)


def _r_string(value: str) -> str:
    return json.dumps(value)
