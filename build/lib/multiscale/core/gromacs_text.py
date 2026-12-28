"""Read resolved GROMACS topology text and its local include files."""

from pathlib import Path
import re


def topology_lines(path: Path, sources: list[Path], *, root: Path | None = None):
    path = path.resolve()
    if root is not None and not path.is_relative_to(root):
        raise ValueError(f"Topology include must be inside {root}: {path}")
    if path in sources:
        raise ValueError(f"Repeated or cyclic topology include: {path}")
    sources.append(path)
    for number, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        content, _, comment = raw.partition(";")
        content = content.strip()
        if not content:
            continue
        include = re.fullmatch(r'#include\s+"([^"]+)"', content)
        if include:
            yield from topology_lines(path.parent / include[1], sources, root=root)
        elif content.startswith("#"):
            raise ValueError(f"Resolve topology preprocessor directives before mapping: {path}:{number}")
        else:
            yield content, comment, f"{path.name}:{number}"
