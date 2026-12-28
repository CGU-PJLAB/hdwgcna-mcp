"""Keep the files of an earlier run of a step, and tell which saved results are out of date."""
from __future__ import annotations

import json
import os
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# The steps whose results each step uses. A result is out of date when one of these ran again after it.
STEP_INPUTS: dict[str, tuple[str, ...]] = {
    "prepare_data": (),
    "setup_metacells": ("prepare_data",),
    "test_soft_powers": ("setup_metacells",),
    "select_soft_power": ("test_soft_powers",),
    "construct_network": ("test_soft_powers",),
    "module_connectivity": ("construct_network",),
    **{step: ("module_connectivity",) for step in (
        "export_modules", "export_hub_genes", "plot_kmes", "plot_module_activity_umap", "plot_module_correlogram",
        "compute_module_scores", "enrichment_analysis", "plot_hub_gene_network", "plot_gene_network_umap", "save_results",
    )},
}


def _result(output_dir: Path, step: str) -> Path:
    return output_dir / "results" / f"{step}_result.json"


def _saved_files(output_dir: Path, step: str) -> list[Path]:
    """Script, result, log and artifacts of the saved run of a step."""
    result = _result(output_dir, step)
    files = [output_dir / "scripts" / f"{step}.R", result, output_dir / "results" / f"{step}.log"]
    try:
        payload = json.loads(result.read_text(encoding="utf-8"))
        files += [Path(item["path"]) for item in payload.get("artifacts") or [] if isinstance(item, dict) and isinstance(item.get("path"), str)]
    except (OSError, ValueError, AttributeError):
        pass
    root = output_dir.resolve()
    return [path for path in dict.fromkeys(files) if path.is_file() and path.resolve().is_relative_to(root)]


def keep_previous(output_dir: Path, step: str) -> Path | None:
    """Copy the saved run of a step to history/ before it runs again. Nothing is removed here."""
    if not _result(output_dir, step).is_file():
        return None
    folder = output_dir / "history" / f"{datetime.now(timezone.utc):%Y%m%dT%H%M%S%f}Z_{step}"
    for path in _saved_files(output_dir, step):
        target = folder / path.resolve().relative_to(output_dir.resolve())
        target.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix.lower() == ".rds":
            # Checkpoints are large and are replaced as a whole, never changed in place, so a second name is enough.
            try:
                os.link(path, target)
                continue
            except OSError:
                pass
        shutil.copy2(path, target)
    return folder


def remove_leftovers(output_dir: Path, kept: Path | None, artifacts: list[dict[str, Any]], state: Path | None) -> None:
    """After a successful rerun, remove artifacts of the earlier run that the new run did not make. They are in history/."""
    if kept is None:
        return
    current = {Path(item["path"]).resolve() for item in artifacts if isinstance(item, dict) and isinstance(item.get("path"), str)}
    if state is not None:
        current.add(state.resolve())
    for saved in kept.rglob("*"):
        relative = saved.relative_to(kept)
        path = output_dir / relative
        if saved.is_file() and relative.parts[0] not in ("scripts", "results") and path.is_file() and path.resolve() not in current:
            path.unlink()


def outdated_steps(output_dir: Path) -> list[str]:
    """Completed steps whose results come from an earlier version of their input."""
    made = {step: _result(output_dir, step).stat().st_mtime_ns for step in STEP_INPUTS if _result(output_dir, step).is_file()}
    outdated: list[str] = []
    for step, inputs in STEP_INPUTS.items():
        # A missing input is a run that started again and failed: its later results cannot be trusted either.
        if step in made and any(name in outdated or name not in made and (output_dir / "scripts" / f"{name}.R").is_file()
                                or made.get(name, 0) > made[step] for name in inputs):
            outdated.append(step)
    return outdated
