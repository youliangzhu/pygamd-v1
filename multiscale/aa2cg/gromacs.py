"""Read AA coordinates and topology metadata directly from GROMACS text files."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import cycle
import math
from pathlib import Path

from multiscale.core.gromacs_text import topology_lines

from .model import MappingSpec


@dataclass(frozen=True)
class GroAtom:
    index: int
    residue_number: int
    residue_name: str
    atom_name: str
    atom_number: int
    x: float
    y: float
    z: float


@dataclass(frozen=True)
class GroFrame:
    title: str
    natoms: int
    atoms: list[GroAtom]
    box: tuple[float, float, float] | None
    box_raw: tuple[float, ...] | None = None


@dataclass(frozen=True)
class AAAtom:
    name: str
    mass: float
    charge: float


@dataclass(frozen=True)
class AATopology:
    name: str
    atoms: tuple[AAAtom, ...]
    molecules: int
    sources: tuple[Path, ...]

    @property
    def atoms_per_molecule(self) -> int:
        return len(self.atoms)

    @property
    def total_atoms(self) -> int:
        return self.molecules * self.atoms_per_molecule

    def source_report(self) -> dict[str, str | list[str]]:
        return {
            "reader": "gromacs_top_text",
            "topology_path": str(self.sources[0]),
            "includes": [str(path) for path in self.sources[1:]],
        }

    def validate_gro(self, frame: GroFrame) -> None:
        if frame.natoms != self.total_atoms:
            raise ValueError(f"AA topology expands to {self.total_atoms} atoms; GRO has {frame.natoms}")
        if frame.box is None or any(not math.isfinite(length) or length <= 0 for length in frame.box):
            raise ValueError("AA GRO must provide finite, positive box lengths")
        for coordinate, atom in zip(frame.atoms, cycle(self.atoms)):
            if coordinate.atom_name != atom.name[:5]:
                raise ValueError(
                    f"AA atom order differs at GRO record {coordinate.index}: "
                    f"topology {atom.name!r}, GRO {coordinate.atom_name!r}"
                )

    def validate_mapping(self, mapping: MappingSpec) -> None:
        if not mapping.beads:
            raise ValueError("AA-to-CG mapping does not define any beads")
        for bead in mapping.beads:
            indices = bead.atom_indices_1based
            if not indices or min(indices) < 1 or max(indices) > self.atoms_per_molecule:
                raise ValueError(
                    f"Bead {bead.name!r} must refer to atoms 1 through {self.atoms_per_molecule} "
                    f"in AA molecule {self.name!r}"
                )


def read_aa_topology(path: str | Path) -> AATopology:
    """Read one repeated AA molecule template and its system composition."""
    path = Path(path)
    if path.suffix.lower() != ".top":
        raise ValueError(f"Expected an AA system topology (.top): {path}")
    sources: list[Path] = []
    atomtypes = {}
    templates = {}
    composition: dict[str, int] = {}
    section, template = "", None
    for content, _, where in topology_lines(path, sources):
        if content.startswith("[") and content.endswith("]"):
            section = content[1:-1].strip().lower()
            continue
        row = content.split()
        if section == "atomtypes":
            atomtypes[row[0]] = row
        elif section == "moleculetype":
            if len(row) != 2 or row[0] in templates:
                raise ValueError(f"Invalid or repeated AA molecule type: {where}")
            template = templates[row[0]] = []
        elif section == "atoms":
            if template is None:
                raise ValueError(f"AA atom list without a molecule type: {where}")
            template.append((row, where))
        elif section == "molecules":
            if len(row) != 2:
                raise ValueError(f"Invalid AA system composition: {where}")
            count = int(row[1])
            if count < 0:
                raise ValueError(f"Negative molecule count: {where}")
            if count:
                composition[row[0]] = composition.get(row[0], 0) + count

    if len(composition) != 1:
        raise ValueError("AA-to-CG text topology mapping requires one repeated molecule type in [ molecules ]")
    name, molecules = next(iter(composition.items()))
    if not templates.get(name):
        raise ValueError(f"No AA atom template defined for {name!r}")

    atoms = []
    for index, (row, where) in enumerate(templates[name], 1):
        if not 6 <= len(row) <= 11 or int(row[0]) != index:
            raise ValueError(f"AA atom indices must be consecutive and start at 1: {where}")
        defaults = atomtypes.get(row[1], [])
        if len(row) < 8 and (len(defaults) not in (6, 7, 8) or defaults[-3] not in {"A", "N", "S", "B", "V", "D"}):
            raise ValueError(f"Missing AA mass or charge for atom type {row[1]!r}: {where}")
        mass = float(row[7] if len(row) >= 8 else defaults[-5])
        charge = float(row[6] if len(row) >= 7 else defaults[-4])
        if not math.isfinite(mass) or mass < 0 or not math.isfinite(charge):
            raise ValueError(f"Invalid AA mass or charge: {where}")
        atoms.append(AAAtom(name=row[4], mass=mass, charge=charge))
    return AATopology(name, tuple(atoms), molecules, tuple(sources))


def _parse_gro_atom_line(line: str, index: int) -> GroAtom:
    """Parse one GRO atom line.

    GROMACS ``.gro`` atom records are fixed-width, but permissive text inputs may
    occasionally be whitespace-separated.  The fixed-width parser is tried first
    and a conservative split fallback is used only if that fails.
    """
    try:
        return GroAtom(
            index=index,
            residue_number=int(line[0:5]),
            residue_name=line[5:10].strip(),
            atom_name=line[10:15].strip(),
            atom_number=int(line[15:20]),
            x=float(line[20:28]),
            y=float(line[28:36]),
            z=float(line[36:44]),
        )
    except (ValueError, IndexError):
        parts = line.split()
        if len(parts) < 6:
            raise ValueError(f"Invalid GRO atom line {index}: {line!r}") from None
        # Common split form: resnr resname atomname atomnr x y z
        if len(parts) >= 7 and parts[0].lstrip("+-").isdigit():
            return GroAtom(
                index=index,
                residue_number=int(parts[0]),
                residue_name=parts[1],
                atom_name=parts[2],
                atom_number=int(parts[3]),
                x=float(parts[4]),
                y=float(parts[5]),
                z=float(parts[6]),
            )
        # Fallback for fixed-width merged residue field split by whitespace, e.g.
        # Some text inputs omit fixed-width spacing. Keep this parser deliberately narrow.
        res_field = parts[0]
        digits = ""
        letters = ""
        for char in res_field:
            if char.isdigit() and not letters:
                digits += char
            else:
                letters += char
        if not digits or not letters or len(parts) < 6:
            raise ValueError(f"Invalid GRO atom line {index}: {line!r}") from None
        return GroAtom(
            index=index,
            residue_number=int(digits),
            residue_name=letters,
            atom_name=parts[1],
            atom_number=int(parts[2]),
            x=float(parts[3]),
            y=float(parts[4]),
            z=float(parts[5]),
        )


def parse_gro(path: str | Path) -> GroFrame:
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"GRO file is too short: {path}")
    title = lines[0].rstrip("\n")
    try:
        natoms = int(lines[1].strip())
    except ValueError as exc:
        raise ValueError(f"Invalid GRO atom count line in {path}: {lines[1]!r}") from exc
    if len(lines) < natoms + 3:
        raise ValueError(f"GRO atom count mismatch: header={natoms}, available={max(0, len(lines) - 3)}")
    atoms = [_parse_gro_atom_line(line, idx) for idx, line in enumerate(lines[2 : 2 + natoms], start=1)]
    box_parts = [float(x) for x in lines[2 + natoms].split()]
    box_raw = tuple(box_parts) if box_parts else None
    box = tuple(box_parts[:3]) if len(box_parts) >= 3 else None
    return GroFrame(title=title, natoms=natoms, atoms=atoms, box=box, box_raw=box_raw)
