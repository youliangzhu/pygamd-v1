from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np


@dataclass
class CgXml:
    timestep: int
    dimensions: int
    natoms: int
    box: tuple[float, float, float, float, float, float]
    positions: np.ndarray
    types: list[str]
    bonds: list[tuple[str, int, int]]
    sections: dict[str, list[list[str]]]

    def rows(self, section: str) -> list[list[str]]:
        return self.sections.get(section, [])


def _rows(node) -> list[list[str]]:
    if node is None or node.text is None:
        return []
    rows = []
    for line in node.text.splitlines():
        fields = line.split()
        if fields:
            rows.append(fields)
    return rows


def read_cg_xml(path: str | Path) -> CgXml:
    root = ET.parse(path).getroot()
    conf = root.find("configuration")
    if conf is None:
        raise ValueError(f"No <configuration> found in {path}")

    natoms = int(conf.attrib["natoms"])
    timestep = int(conf.attrib.get("time_step", 0))
    dimensions = int(conf.attrib.get("dimensions", 3))

    box_node = conf.find("box")
    if box_node is None:
        raise ValueError(f"No <box> found in {path}")
    box = (
        float(box_node.attrib.get("lx", 0.0)),
        float(box_node.attrib.get("ly", 0.0)),
        float(box_node.attrib.get("lz", 0.0)),
        float(box_node.attrib.get("xy", 0.0)),
        float(box_node.attrib.get("xz", 0.0)),
        float(box_node.attrib.get("yz", 0.0)),
    )

    sections = {child.tag: _rows(child) for child in conf}
    positions = np.asarray([[float(v) for v in row[:3]] for row in sections.get("position", [])], dtype=float)
    if positions.shape != (natoms, 3):
        raise ValueError(f"position count mismatch: expected {natoms}, got {len(positions)}")

    types = [str(row[0]) for row in sections.get("type", [])]
    if len(types) != natoms:
        raise ValueError(f"type count mismatch: expected {natoms}, got {len(types)}")

    bonds = []
    for row in sections.get("bond", []):
        if len(row) >= 3:
            bonds.append((str(row[0]), int(row[1]), int(row[2])))

    return CgXml(
        timestep=timestep,
        dimensions=dimensions,
        natoms=natoms,
        box=box,
        positions=positions,
        types=types,
        bonds=bonds,
        sections=sections,
    )


def read_native_graph(path):
    import numpy as np
    import xml.etree.ElementTree as ET
    from multiscale.core.records import file_hash
    raw = Path(path).read_bytes()
    if b'<!DOCTYPE' in raw.upper() or b'<!ENTITY' in raw.upper():
        raise ValueError('XML entities/DTDs are unsupported')
    root = ET.fromstring(raw)
    configs = root.findall('configuration')
    if len(configs) != 1:
        raise ValueError('Expected one configuration')
    c = configs[0]
    tags = [n.tag for n in c]
    if len(tags) != len(set(tags)):
        raise ValueError('Duplicate configuration field')
    b = c.find('box')
    box = np.array([float(b.attrib[k]) for k in ('lx', 'ly', 'lz')])
    if np.any(box <= 0) or not np.isfinite(box).all() or any(float(b.get(k, '0')) != 0 for k in ('xy', 'xz', 'yz')):
        raise ValueError('Expected positive orthorhombic box')
    n = int(c.attrib['natoms'])
    def rows(tag, width, optional=False):
        node = c.find(tag)
        if node is None:
            if optional:
                return []
            raise ValueError('Missing CG field: ' + tag)
        values = [v.split() for v in (node.text or '').splitlines() if v.strip()]
        if any(len(v) != width for v in values) or int(node.get('num', len(values))) != len(values):
            raise ValueError('Invalid CG field: ' + tag)
        return values
    types = [r[0] for r in rows('type', 1)]
    xyz = np.asarray(rows('position', 3), dtype=float)
    images = np.asarray(rows('image', 3, True) or [[0, 0, 0]] * n, dtype=np.int64)
    bonds = [(label, int(i), int(j)) for label, i, j in rows('bond', 3, optional=n == 1)]
    if len(types) != n or xyz.shape != (n, 3) or images.shape != (n, 3) or not np.isfinite(xyz).all():
        raise ValueError('CG particle fields differ')
    if len({tuple(sorted((i,j))) for _,i,j in bonds}) != len(bonds) or any(not 0 <= i < n or not 0 <= j < n or i == j for _,i,j in bonds):
        raise ValueError('Invalid or duplicate CG bonds')
    flags = {}
    for name in ('init', 'cris'):
        present = [tag for tag in (name, 'h_' + name) if c.find(tag) is not None]
        if len(present) > 1:
            raise ValueError('Duplicate CG flag aliases')
        if present:
            flags[name] = [int(v[0]) for v in rows(present[0], 1)]
            if len(flags[name]) != n:
                raise ValueError('CG flag count differs')
    return {'types': types, 'xyz': xyz, 'images': images, 'box': box, 'bonds': bonds,
            'angles': [(r[0], *map(int, r[1:])) for r in rows('angle', 4, True)],
            'flags': flags, 'sha256': file_hash(path), 'path': str(Path(path).resolve())}


