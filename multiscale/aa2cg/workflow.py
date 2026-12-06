"""Execution of the unified AA-to-CG JSON workflow."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable

from multiscale.core.cg_system import CGSystem, load_cgsystem_json

from .exporters.galamost import export_galamost_auxiliary, export_galamost_topology
from .exporters.gromacs import export_gromacs_scaffold
from .exporters.lammps import export_lammps_scaffold
from .gromacs import read_aa_topology
from .json_config import AA2CGConfig, load_aa2cg_config
from .mapper import StructureMapReport, map_structure_to_cgsystem, write_mapped_structure


def _write_json(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _export_galamost(config: AA2CGConfig, system: CGSystem) -> dict[str, Any]:
    if not config.galamost.enabled:
        return {"enabled": False, "status": "skipped"}
    topology = export_galamost_topology(system, config.galamost.directory, eps=config.galamost.epsilon)
    auxiliary = export_galamost_auxiliary(system, config.galamost.directory)
    topology_report = topology.to_dict()
    _write_json(config.galamost.directory / "pygamd_export_report.json", topology_report)
    _write_json(config.galamost.directory / "pygamd_aux_report.json", auxiliary.to_dict())
    inbox_report = dict(topology_report.pop("topology_inbox"))
    topology_report["ok"] = topology.topology_ok
    return {
        "enabled": True,
        "ok": bool(topology.ok and auxiliary.ok),
        "directory": str(config.galamost.directory),
        "topology": topology_report,
        "topology_inbox": inbox_report,
        "auxiliary": auxiliary.to_dict(),
    }


def _export_gromacs(config: AA2CGConfig, system: CGSystem) -> dict[str, Any]:
    if not config.gromacs.enabled:
        return {"enabled": False, "status": "skipped"}
    report = export_gromacs_scaffold(system, config.gromacs.directory)
    _write_json(config.gromacs.directory / "gromacs_export_report.json", report.to_dict())
    return {
        "enabled": True,
        "ok": report.ok,
        "directory": str(config.gromacs.directory),
        "report": report.to_dict(),
    }


def _export_lammps(config: AA2CGConfig, system: CGSystem) -> dict[str, Any]:
    if not config.lammps.enabled:
        return {"enabled": False, "status": "skipped"}
    report = export_lammps_scaffold(system, config.lammps.directory)
    _write_json(config.lammps.directory / "lammps_export_report.json", report.to_dict())
    return {
        "enabled": True,
        "ok": report.ok,
        "directory": str(config.lammps.directory),
        "report": report.to_dict(),
    }


def _mapping_payload(
    report: StructureMapReport,
    *,
    kept: bool,
    directory: Path | None,
    config_path: Path,
) -> dict[str, Any]:
    """Return an audit payload without exposing temporary file paths."""

    if kept:
        payload = report.to_dict()
        payload["artifacts"] = {
            "kept": True,
            "directory": str(directory),
            "files": dict(report.files),
        }
        return payload

    return {
        "artifacts": {
            "kept": False,
            "directory": None,
            "files": {},
        },
        "counts": report.counts,
        "checks": report.checks,
        "warnings": report.warnings,
        "topology_source": report.topology_source,
        "entrypoint": "run",
        "config": str(config_path),
        "backend": "internal",
        "ok": report.ok,
    }


def run_aa2cg_config(
    path: str | Path,
    *,
    log: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Run mapping and selected exporters from one ``multiscale.aa2cg.v1`` JSON file.

    Mapping diagnostics are intermediate artifacts and are not retained by
    default. Set ``output.mapping_artifacts`` to ``true`` (or an object with a
    custom directory) when ``cg_system_mapped.json``, ``cg.xmol``, the mapping
    CSV, and the VMD helper script are needed for debugging or auditing.
    """

    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if document.get("schema") == "multiscale.aa2cg.template.v1":
        from .template import run_template_config
        return run_template_config(path)
    if "model" in document.get("input", {}):
        from .coordinates import run_native_config
        return run_native_config(path)
    config = load_aa2cg_config(path, require_files=True)
    aa_topology = read_aa_topology(config.topology_top)
    config.output_root.mkdir(parents=True, exist_ok=True)
    if config.keep_mapping_artifacts:
        config.mapped_directory.mkdir(parents=True, exist_ok=True)

    resolved_config_path = config.output_root / "aa2cg_resolved.json"
    _write_json(resolved_config_path, config.to_resolved_dict())
    if log:
        log(f"[aa2cg] config: {config.path}")
        log(f"[aa2cg] output: {config.output_root}")
        log("[aa2cg] mapping AA coordinates to CGSystem")

    cgsystem_path: Path | None = None
    if config.keep_mapping_artifacts:
        map_report = write_mapped_structure(
            aa_topology=aa_topology,
            coordinates=config.coordinates_gro,
            mapping=config.mapping,
            cg_topology=config.topology,
            outdir=config.mapped_directory,
        )
        cgsystem_path = Path(map_report.files["cgsystem"])
        system = load_cgsystem_json(cgsystem_path)
        if log:
            log(f"[aa2cg] mapping artifacts retained: {config.mapped_directory}")
    else:
        system, map_report = map_structure_to_cgsystem(
            aa_topology=aa_topology,
            coordinates=config.coordinates_gro,
            mapping=config.mapping,
            cg_topology=config.topology,
        )
        if log:
            log("[aa2cg] mapping artifacts are intermediate and were not retained")

    exports = {
        "galamost": _export_galamost(config, system),
        "gromacs": _export_gromacs(config, system),
        "lammps": _export_lammps(config, system),
    }
    step_ok = [map_report.ok]
    for item in exports.values():
        if item.get("enabled"):
            step_ok.append(bool(item.get("ok")))

    report_path = config.output_root / "aa2cg_run_report.json"
    mapping_payload = _mapping_payload(
        map_report,
        kept=config.keep_mapping_artifacts,
        directory=config.mapped_directory if config.keep_mapping_artifacts else None,
        config_path=config.path,
    )
    report = {
        "schema": "multiscale.aa2cg.run.v1",
        "ok": all(step_ok),
        "name": config.name,
        "config": str(config.path),
        "output_directory": str(config.output_root),
        "input_contract": {
            "coordinates_used_as_is": True,
            "periodic_coordinate_preprocessing_performed": False,
            "user_responsible_for_coordinate_suitability": True,
        },
        "mapping": mapping_payload,
        "exports": exports,
        "files": {
            "run_report": str(report_path),
            "resolved_config": str(resolved_config_path),
            "cgsystem": str(cgsystem_path) if cgsystem_path is not None else None,
            "galamost_topology": (
                str(config.galamost.directory / "topology.xml") if config.galamost.enabled else None
            ),
            "galamost_topology_inbox": (
                str(config.galamost.directory / "topology_inbox.xml") if config.galamost.enabled else None
            ),
        },
    }
    _write_json(report_path, report)
    return report
