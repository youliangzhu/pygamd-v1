"""Explicit numerical force-field assembly for Multiscale.

This module is independent of simulation engines and parameter providers.  A
small, immutable JSON library is compiled once from the already supplied OPLS
tables.  Runtime matching uses that JSON, exact tokens and the single wildcard
token ``X``.  A literal type such as ``C*`` is not a regular expression.

Internal matching policy is deliberately explicit: the greatest number of
literal tokens wins; declared priority breaks ties at that specificity; equally
specific, equally ranked different potentials are an error.  Source table order
is never used as a silent tie breaker.  Function 9 terms of one pattern are
additive, whereas conflicting single-potential rows are rejected.  Improper
quadruples must be supplied by a chemical recipe, in its documented order; this
module does not mistake every degree-three atom for an improper center.

Conventions in ``multiscale.numeric_ff.v1``:
  bond 1:       [r0_nm, k_kJ_mol_nm2], U = k*(r-r0)^2/2
  angle 1:      [theta0_degrees, k_kJ_mol_rad2], U = k*(theta-theta0)^2/2
  proper 3:     [C0..C5_kJ_mol], U = sum Cn*cos(phi-pi)^n
  proper 1/9:   [phase_degrees, k_kJ_mol, multiplicity], U = k*(1+cos(n*phi-phase))
  improper 2:   [xi0_degrees, k_kJ_mol_rad2], harmonic wrapped angular displacement
  improper 4:   [phase_degrees, k_kJ_mol, multiplicity], same periodic expression

Angles are only stored in degrees for source fidelity; force constants are per
radian squared.  Charges are explicit atom inputs, never globally neutralized.
Completeness is not physical validation and never sets MD readiness to true.
"""
from __future__ import annotations

from collections import Counter, defaultdict, deque
from copy import deepcopy
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


LIBRARY_SCHEMA = "multiscale.numeric_library.v1"
MODEL_SCHEMA = "multiscale.numeric_ff.v1"
SECTIONS = ("bonds", "angles", "propers", "impropers")
ARITIES = {"bonds": 2, "angles": 3, "propers": 4, "impropers": 4}
FUNCTION_LENGTHS = {("bonds", 1): 2, ("angles", 1): 2,
                    ("propers", 1): 3, ("propers", 3): 6, ("propers", 9): 3,
                    ("impropers", 2): 2, ("impropers", 4): 3}
UNITS = {"length": "nm", "energy": "kJ/mol", "charge": "e", "mass": "amu",
         "stored_angle": "degree", "angular_force_constant": "kJ/mol/radian^2"}
DEFAULT_SETTINGS = {"combination_rule": "geometric", "fudge_lj": 0.5,
                    "fudge_qq": 0.5, "coulomb_constant": 138.935456,
                    "exclusion_policy": "shortest_bond_distance_le_3",
                    "pair14_policy": "shortest_bond_distance_eq_3"}


class ParameterError(ValueError):
    """A query cannot be assigned without a force-field policy decision."""


class MissingParameter(ParameterError):
    pass


class AmbiguousParameter(ParameterError):
    pass


def _finite(value: Any, label: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    return number


def _integer(value: Any, label: str) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{label} must be an integer, not bool")
    out = int(value)
    if out != value:
        raise ValueError(f"{label} must be an integer")
    return out


def interaction_is_zero(section: str, function: int, parameters: Sequence[float]) -> bool:
    """True only for an explicitly present potential with zero amplitude."""
    if section == "propers" and function == 3:
        return all(x == 0.0 for x in parameters)
    return parameters[1] == 0.0


@dataclass(frozen=True)
class ParameterRecord:
    section: str
    types: tuple[str, ...]
    function: int
    parameters: tuple[float, ...]
    source: str
    line: int
    comment: str = ""
    priority: int = 0

    def __post_init__(self) -> None:
        _integer(self.function, "potential function")
        _integer(self.line, "source line")
        _integer(self.priority, "parameter priority")
        if self.section not in ARITIES or len(self.types) != ARITIES[self.section]:
            raise ValueError("invalid parameter section or type arity")
        if any(not isinstance(t, str) or not t or any(c.isspace() for c in t) for t in self.types):
            raise ValueError("atom types must be nonempty individual tokens")
        expected = FUNCTION_LENGTHS.get((self.section, self.function))
        if expected is None:
            raise ValueError(f"unsupported potential {self.section} function {self.function}")
        if len(self.parameters) != expected or not all(math.isfinite(x) for x in self.parameters):
            raise ValueError("invalid potential parameter count or nonfinite value")
        if (self.section, self.function) in (("bonds", 1), ("angles", 1), ("impropers", 2)):
            if self.parameters[1] < 0:
                raise ValueError("negative harmonic force constant")
        if self.section == "bonds" and self.parameters[0] <= 0:
            raise ValueError("harmonic equilibrium bond length must be positive")
        if self.section == "angles" and not 0 <= self.parameters[0] <= 180:
            raise ValueError("equilibrium angle must be in [0, 180] degrees")
        if ((self.function in (1, 9) and self.section == "propers") or
                (self.function == 4 and self.section == "impropers")):
            n = self.parameters[2]
            if n != int(n) or n < 1:
                raise ValueError("periodic multiplicity must be a positive integer")
        if not self.source or self.line < 0:
            raise ValueError("parameter provenance source and nonnegative line are required")

    @property
    def explicit_zero(self) -> bool:
        return interaction_is_zero(self.section, self.function, self.parameters)

    @property
    def record_id(self) -> str:
        raw = json.dumps(self.to_dict(include_id=False), sort_keys=True, separators=(",", ":"))
        return "p_" + sha256(raw.encode("utf-8")).hexdigest()[:20]

    def to_dict(self, *, include_id: bool = True) -> dict[str, Any]:
        value = {"section": self.section, "types": list(self.types), "function": self.function,
                 "parameters": list(self.parameters), "source": self.source,
                 "line": self.line, "comment": self.comment, "priority": self.priority,
                 "explicit_zero": self.explicit_zero}
        if include_id:
            value["id"] = self.record_id
        return value

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "ParameterRecord":
        return cls(str(value["section"]), tuple(value["types"]), _integer(value["function"], "function"),
                   tuple(_finite(x, "parameter") for x in value["parameters"]),
                   str(value["source"]), _integer(value.get("line", 0), "source line"),
                   str(value.get("comment", "")), _integer(value.get("priority", 0), "priority"))


def _potential_signature(records: Sequence[ParameterRecord]) -> tuple:
    return tuple(sorted((r.function, r.parameters) for r in records))


class ParameterLibrary:
    """Read-only matching view; queries are cached by section and literal types."""

    def __init__(self, records: Iterable[ParameterRecord | Mapping[str, Any]],
                 atomtypes: Mapping[str, Mapping[str, Any]] | None = None,
                 provenance: Mapping[str, Any] | None = None,
                 macros: Mapping[str, Mapping[str, Any]] | None = None):
        self.records = tuple(r if isinstance(r, ParameterRecord) else ParameterRecord.from_dict(r)
                             for r in records)
        self.atomtypes = deepcopy(dict(atomtypes or {}))
        self.provenance = deepcopy(dict(provenance or {}))
        self.macros = deepcopy(dict(macros or {}))
        self._sections = {s: tuple(r for r in self.records if r.section == s) for s in SECTIONS}
        self._cache: dict[tuple, tuple[ParameterRecord, ...] | ParameterError] = {}

    def match(self, section: str, types: Sequence[str], function: int | None = None,
              *, allow_reverse: bool | None = None) -> tuple[ParameterRecord, ...]:
        if section not in ARITIES or len(types) != ARITIES[section]:
            raise ValueError("query section/type arity mismatch")
        if allow_reverse is None:
            allow_reverse = section != "impropers"
        query = tuple(types)
        key = (section, query, function, bool(allow_reverse))
        if key in self._cache:
            cached = self._cache[key]
            if isinstance(cached, ParameterError):
                raise cached
            return cached
        candidates = []
        for record in self._sections[section]:
            if function is not None and record.function != function:
                continue
            forward = all(t == "X" or t == q for t, q in zip(record.types, query))
            reverse = allow_reverse and all(t == "X" or t == q for t, q in zip(record.types, query[::-1]))
            if forward or reverse:
                candidates.append(record)
        if not candidates:
            error = MissingParameter(f"no {section} parameter for {'-'.join(query)}" +
                                     (f" function {function}" if function is not None else ""))
            self._cache[key] = error
            raise error
        best = max((sum(t != "X" for t in r.types), r.priority) for r in candidates)
        selected = [r for r in candidates if (sum(t != "X" for t in r.types), r.priority) == best]
        groups: dict[tuple, list[ParameterRecord]] = defaultdict(list)
        for r in selected:
            pattern = min(r.types, r.types[::-1]) if allow_reverse else r.types
            groups[(pattern, r.function)].append(r)
        groups_resolved = []
        for _, rows in sorted(groups.items()):
            unique: dict[tuple, ParameterRecord] = {}
            for row in rows:
                # Duplicate identical table rows must not duplicate an energy.
                unique.setdefault((row.function, row.parameters), row)
            if rows[0].function != 9 and len(unique) > 1:
                error = AmbiguousParameter(f"conflicting {section} rows for {'-'.join(query)}: " +
                                           ", ".join(f"{x.source}:{x.line}" for x in rows))
                self._cache[key] = error
                raise error
            groups_resolved.append(tuple(sorted(unique.values(), key=lambda r: (r.function, r.parameters))))
        signatures = {_potential_signature(rows) for rows in groups_resolved}
        if len(signatures) != 1:
            error = AmbiguousParameter(f"equally specific {section} patterns disagree for {'-'.join(query)}: " +
                                       ", ".join(f"{r.source}:{r.line}" for r in selected))
            self._cache[key] = error
            raise error
        answer = groups_resolved[0]
        self._cache[key] = answer
        return answer

    def atom_type(self, name: str) -> dict[str, Any]:
        if name not in self.atomtypes:
            raise MissingParameter(f"no nonbonded atom type {name}")
        return deepcopy(self.atomtypes[name])

    def with_records(self, extra: Iterable[ParameterRecord | Mapping[str, Any]],
                     *, provenance: Mapping[str, Any] | None = None) -> "ParameterLibrary":
        return ParameterLibrary((*self.records, *extra), self.atomtypes,
                                {**self.provenance, **dict(provenance or {})}, self.macros)

    def to_dict(self) -> dict[str, Any]:
        return {"schema": LIBRARY_SCHEMA, "units": dict(UNITS),
                "matching_policy": "most_literal_tokens_then_declared_priority_conflicts_are_errors",
                "atomtypes": deepcopy(self.atomtypes),
                "records": [r.to_dict() for r in self.records],
                "macros": deepcopy(self.macros), "provenance": deepcopy(self.provenance)}

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "ParameterLibrary":
        if value.get("schema") != LIBRARY_SCHEMA:
            raise ValueError("unsupported numeric library schema")
        if value.get("units") != UNITS:
            raise ValueError("numeric library units differ from documented contract")
        return cls(value["records"], value.get("atomtypes"), value.get("provenance"), value.get("macros"))


def _active_lines(text: str, source: str, defines: Iterable[str] = ()):
    """Bounded preprocessor for supplied tables, never executing includes/code."""
    symbols = set(defines)
    active = True
    stack: list[tuple[bool, bool, bool]] = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        content, _, comment = raw.partition(";")
        content = content.strip()
        if not content:
            continue
        if content.endswith("\\"):
            raise ValueError(f"{source}:{lineno}: continued directives are unsupported")
        if content.startswith("#"):
            parts = content[1:].split()
            directive = parts[0] if parts else ""
            if directive in ("ifdef", "ifndef"):
                if len(parts) != 2:
                    raise ValueError(f"{source}:{lineno}: malformed condition")
                condition = parts[1] in symbols
                if directive == "ifndef":
                    condition = not condition
                stack.append((active, condition, False))
                active = active and condition
            elif directive == "else":
                if len(parts) != 1 or not stack or stack[-1][2]:
                    raise ValueError(f"{source}:{lineno}: invalid #else")
                parent, condition, _ = stack[-1]
                stack[-1] = parent, condition, True
                active = parent and not condition
            elif directive == "endif":
                if len(parts) != 1 or not stack:
                    raise ValueError(f"{source}:{lineno}: invalid #endif")
                active = stack.pop()[0]
            elif directive == "define":
                if active:
                    if len(parts) < 2:
                        raise ValueError(f"{source}:{lineno}: malformed #define")
                    symbols.add(parts[1])
                    yield lineno, content, comment.strip()
            elif directive == "undef":
                if active and len(parts) == 2:
                    symbols.discard(parts[1])
                elif active:
                    raise ValueError(f"{source}:{lineno}: malformed #undef")
            else:
                raise ValueError(f"{source}:{lineno}: unsupported directive #{directive}")
        elif active:
            yield lineno, content, comment.strip()
    if stack:
        raise ValueError(f"{source}: unterminated preprocessor conditional")


def parse_bonded_table(text: str, source: str = "bonded.itp", *,
                       defines: Iterable[str] = ()) -> tuple[list[ParameterRecord], dict[str, Any], dict[str, int]]:
    records: list[ParameterRecord] = []
    macros = {}
    ignored = Counter()
    section = ""
    for line, content, comment in _active_lines(text, source, defines):
        if content.startswith("#define"):
            tokens = content.split()
            name = tokens[1]
            values = tokens[2:]
            if name in macros and macros[name]["tokens"] != values:
                raise ValueError(f"{source}:{line}: conflicting macro {name}")
            macros[name] = {"tokens": values, "source": source, "line": line, "comment": comment}
            continue
        if content.startswith("["):
            if not content.endswith("]"):
                raise ValueError(f"{source}:{line}: invalid section")
            section = content[1:-1].strip()
            continue
        arity = {"bondtypes": 2, "angletypes": 3, "dihedraltypes": 4}.get(section)
        if arity is None:
            ignored[section or "no_section"] += 1
            continue
        parts = content.split()
        if len(parts) <= arity:
            raise ValueError(f"{source}:{line}: truncated parameter row")
        try:
            function = int(parts[arity])
            target = {"bondtypes": "bonds", "angletypes": "angles"}.get(section)
            if target is None:
                target = "impropers" if function in (2, 4) else "propers"
            values = parts[arity + 1:]
            if len(values) == 1 and values[0] in macros:
                values = macros[values[0]]["tokens"]
            records.append(ParameterRecord(target, tuple(parts[:arity]), function,
                                           tuple(_finite(x, "parameter") for x in values),
                                           source, line, comment))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"{source}:{line}: {exc}") from exc
    return records, macros, dict(ignored)


def parse_nonbonded_table(text: str, source: str = "ffnonbonded.itp") -> dict[str, Any]:
    records = {}
    section = ""
    for line, content, comment in _active_lines(text, source):
        if content.startswith("#"):
            raise ValueError(f"{source}:{line}: macro atom-type definitions unsupported")
        if content.startswith("[") and content.endswith("]"):
            section = content[1:-1].strip()
            continue
        if section != "atomtypes":
            continue
        parts = content.split()
        if len(parts) == 8:
            name, bonded, atomic_number, mass, charge, ptype, sigma, epsilon = parts
            atomic_number = int(atomic_number)
        elif len(parts) == 7:
            name, bonded, mass, charge, ptype, sigma, epsilon = parts
            atomic_number = None
        else:
            raise ValueError(f"{source}:{line}: expected seven or eight atom-type fields")
        row = {"name": name, "bonded_type": bonded, "atomic_number": atomic_number,
               "mass": _finite(mass, "mass"), "template_charge": _finite(charge, "charge"),
               "particle_type": ptype, "sigma": _finite(sigma, "sigma"),
               "epsilon": _finite(epsilon, "epsilon"), "source": source, "line": line,
               "comment": comment}
        if row["mass"] < 0 or row["sigma"] < 0 or row["epsilon"] < 0:
            raise ValueError(f"{source}:{line}: negative mass/LJ coefficient")
        if name in records:
            raise ValueError(f"{source}:{line}: duplicate nonbonded atom type {name}")
        records[name] = row
    return records


def compile_library(bonded_path: str | Path, nonbonded_path: str | Path, *,
                    defines: Iterable[str] = ()) -> ParameterLibrary:
    """Build-time data conversion; this never launches GROMACS or a provider."""
    bonded_path, nonbonded_path = Path(bonded_path), Path(nonbonded_path)
    defines = tuple(defines)
    bonded_bytes, nonbonded_bytes = bonded_path.read_bytes(), nonbonded_path.read_bytes()
    records, macros, ignored = parse_bonded_table(bonded_bytes.decode("utf-8"), bonded_path.name,
                                                defines=defines)
    nonbonded = parse_nonbonded_table(nonbonded_bytes.decode("utf-8"), nonbonded_path.name)
    return ParameterLibrary(records, nonbonded, {
        "sources": [{"file": p.name, "sha256": sha256(b).hexdigest(), "bytes": len(b)}
                    for p, b in ((bonded_path, bonded_bytes), (nonbonded_path, nonbonded_bytes))],
        "preprocessor_defines": sorted(defines), "ignored_active_sections": ignored,
        "note": "Existing supplied force-field data compiled once; no engine executable dependency. "
                "Macro definitions are preserved as evidence and are not automatically assigned to chemical centers."
    }, macros)


@lru_cache(maxsize=1)
def load_bundled_library() -> ParameterLibrary:
    path = Path(__file__).resolve().parent / "assets" / "numeric_opls.json"
    return ParameterLibrary.from_dict(json.loads(path.read_text(encoding="utf-8")))


def _bond_pairs(n_atoms: int, bonds: Iterable[Any]) -> tuple[tuple[int, int], ...]:
    pairs = []
    seen = set()
    for bond in bonds:
        if isinstance(bond, Mapping):
            indices = bond.get("atoms")
            if indices is None:
                indices = [bond["i"], bond["j"]]
        else:
            indices = bond
        if len(indices) != 2:
            raise ValueError("bond must contain two atom indices")
        i, j = (_integer(x, "bond atom index") for x in indices)
        if not (0 <= i < n_atoms and 0 <= j < n_atoms) or i == j:
            raise ValueError(f"invalid bond {i}, {j}")
        pair = min(i, j), max(i, j)
        if pair in seen:
            raise ValueError(f"duplicate bond {pair}")
        seen.add(pair)
        pairs.append(pair)
    return tuple(sorted(pairs))


def graph_terms(n_atoms: int, bonds: Iterable[Any]) -> dict[str, Any]:
    """Enumerate unique local terms and shortest-path exclusions without NxN arrays."""
    n_atoms = _integer(n_atoms, "atom count")
    if n_atoms < 0:
        raise ValueError("negative atom count")
    pairs = _bond_pairs(n_atoms, bonds)
    neighbors: list[list[int]] = [[] for _ in range(n_atoms)]
    for i, j in pairs:
        neighbors[i].append(j)
        neighbors[j].append(i)
    for n in neighbors:
        n.sort()
    angles = [(i, j, k) for j, n in enumerate(neighbors) for i, k in combinations(n, 2)]
    propers = []
    for j, k in pairs:
        for i in neighbors[j]:
            if i == k:
                continue
            for l in neighbors[k]:
                if l == j or i == l:
                    continue
                term = i, j, k, l
                propers.append(min(term, term[::-1]))
    # Each unique central bond is visited once, including rings. Distinct four-
    # atom paths stay distinct even if the two end atoms have a shorter route.
    propers.sort()
    exclusions = []
    pair14 = []
    for origin in range(n_atoms):
        distance = {origin: 0}
        todo = deque([origin])
        while todo:
            i = todo.popleft()
            if distance[i] == 3:
                continue
            for j in neighbors[i]:
                if j in distance:
                    continue
                distance[j] = distance[i] + 1
                todo.append(j)
        for j, d in sorted(distance.items()):
            if j > origin and d:
                exclusions.append((origin, j))
                if d == 3:
                    pair14.append((origin, j))
    components = []
    unvisited = set(range(n_atoms))
    while unvisited:
        start = min(unvisited)
        unvisited.remove(start)
        comp, todo = [], [start]
        while todo:
            i = todo.pop()
            comp.append(i)
            for j in neighbors[i]:
                if j in unvisited:
                    unvisited.remove(j)
                    todo.append(j)
        components.append(sorted(comp))
    return {"bonds": list(pairs), "angles": angles, "propers": propers,
            "exclusions": exclusions, "pairs14": pair14, "components": components,
            "neighbors": neighbors}


def _checked_atoms(atoms: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    result = []
    uids = set()
    for index, original in enumerate(atoms):
        atom = deepcopy(dict(original))
        if _integer(atom.get("id", index), "atom id") != index:
            raise ValueError("atom id must equal its zero-based position")
        atom["id"] = index
        for name in ("uid", "element", "bonded_type"):
            if not isinstance(atom.get(name), str) or not atom[name]:
                raise ValueError(f"atom {index} has no explicit {name}")
        if atom["uid"] in uids:
            raise ValueError(f"duplicate atom uid {atom['uid']}")
        uids.add(atom["uid"])
        for name in ("mass", "charge", "sigma", "epsilon"):
            if name not in atom:
                raise ValueError(f"atom {index} has no explicit {name}")
            atom[name] = _finite(atom[name], f"atom {index} {name}")
        if atom["mass"] <= 0 or atom["sigma"] < 0 or atom["epsilon"] < 0:
            raise ValueError(f"invalid atom {index} mass/LJ parameters")
        result.append(atom)
    return result


def _coordinates(values: Any, n: int) -> list[list[float]] | None:
    if values is None:
        return None
    if len(values) != n:
        raise ValueError("position count differs from atoms")
    result = []
    for p in values:
        if len(p) != 3:
            raise ValueError("positions must have exactly three coordinates")
        result.append([_finite(v, "coordinate") for v in p])
    return result


def assemble_model(atoms: Sequence[Mapping[str, Any]], bonds: Iterable[Any],
                   library: ParameterLibrary | None = None, *,
                   positions_nm: Any = None, box_nm: Sequence[float] | None = None,
                   impropers: Sequence[Mapping[str, Any] | Sequence[int]] | None = None,
                   improper_policy: str | None = None,
                   charge_provenance: str | Mapping[str, Any] | None = None,
                   expected_total_charge: float | None = None,
                   charge_tolerance: float = 1e-5,
                   overrides: Mapping[str, Sequence[Mapping[str, Any]]] | None = None,
                   omitted_propers: Sequence[Mapping[str, Any]] = (),
                   settings: Mapping[str, Any] | None = None,
                   provenance: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Assemble assigned atoms and graph into an explicit, auditable model.

    ``overrides`` keys are section names, with entries containing ``atoms``,
    ``function``, ``parameters`` and ``provenance``.  Overrides are exact atom
    instances, not type aliases.  Every requested graph term is either emitted,
    explicitly omitted with a reason, or recorded as missing/ambiguous.  An
    overridden multi-term proper must have function 9 and distinct terms.
    """
    library = library or load_bundled_library()
    atom_rows = _checked_atoms(atoms)
    graph = graph_terms(len(atom_rows), bonds)
    merged_settings = {**DEFAULT_SETTINGS, **dict(settings or {})}
    if merged_settings["combination_rule"] != "geometric":
        raise ValueError("this OPLS assembly contract requires geometric sigma and epsilon mixing")
    for key in ("fudge_lj", "fudge_qq", "coulomb_constant"):
        merged_settings[key] = _finite(merged_settings[key], key)
        if merged_settings[key] < 0:
            raise ValueError(f"negative {key}")
    if merged_settings["exclusion_policy"] != DEFAULT_SETTINGS["exclusion_policy"] or merged_settings["pair14_policy"] != DEFAULT_SETTINGS["pair14_policy"]:
        raise ValueError("unsupported exclusion or 1-4 policy")
    positions = _coordinates(positions_nm, len(atom_rows))
    if box_nm is not None:
        if len(box_nm) != 3:
            raise ValueError("only orthorhombic box lengths are supported")
        box_nm = [_finite(x, "box length") for x in box_nm]
        if any(x <= 0 for x in box_nm):
            raise ValueError("box lengths must be positive")
    interactions: dict[str, list[dict[str, Any]]] = {s: [] for s in SECTIONS}
    parameter_records = {}
    record_ids: dict[ParameterRecord, str] = {}
    missing, ambiguous = [], []
    blockers = []
    override_map: dict[tuple, list[ParameterRecord]] = defaultdict(list)
    for section, values in (overrides or {}).items():
        if section not in SECTIONS:
            raise ValueError(f"unknown override section {section}")
        for value in values:
            ids = tuple(_integer(x, "override atom") for x in value["atoms"])
            if len(ids) != ARITIES[section] or len(set(ids)) != len(ids) or any(x < 0 or x >= len(atom_rows) for x in ids):
                raise ValueError("invalid override atom indices")
            prov = value.get("provenance")
            if not prov:
                raise ValueError("an override requires source provenance")
            if isinstance(prov, str):
                prov = {"source": prov}
            record = ParameterRecord(section, tuple(atom_rows[x]["bonded_type"] for x in ids),
                                     _integer(value["function"], "function"), tuple(_finite(x, "override parameter") for x in value["parameters"]),
                                     str(prov["source"]), _integer(prov.get("line", 0), "source line"),
                                     str(prov.get("comment", "explicit atom-instance override")), 0)
            key = ids if section == "impropers" else min(ids, ids[::-1])
            override_map[(section, key)].append(record)
    omitted = {}
    for value in omitted_propers:
        ids = tuple(_integer(x, "omitted proper atom") for x in value["atoms"])
        if len(ids) != 4 or not value.get("reason") or not value.get("provenance"):
            raise ValueError("proper omission needs four atoms, reason and provenance")
        key = min(ids, ids[::-1])
        if key in omitted:
            raise ValueError("duplicate omitted proper")
        omitted[key] = deepcopy(dict(value))
    proper_set = set(graph["propers"])
    if any(k not in proper_set for k in omitted):
        raise ValueError("an omitted proper is not a four-atom graph path")
    seen_overrides = set()

    def emit(section: str, ids: tuple[int, ...], function: int | None = None) -> None:
        types = tuple(atom_rows[x]["bonded_type"] for x in ids)
        key = ids if section == "impropers" else min(ids, ids[::-1])
        if section == "propers" and key in omitted:
            if (section, key) in override_map:
                raise ValueError("a proper cannot be both overridden and omitted")
            return
        if (section, key) in override_map:
            records = tuple(override_map[(section, key)])
            seen_overrides.add((section, key))
            if len(records) > 1 and not all(r.function == 9 for r in records):
                raise ValueError("duplicate overrides require explicitly additive function 9")
            if len(set((r.function, r.parameters) for r in records)) != len(records):
                raise ValueError("duplicate identical override potential")
            if function is not None and any(r.function != function for r in records):
                raise ValueError("override function conflicts with required improper function")
        else:
            try:
                records = library.match(section, types, function)
            except MissingParameter as exc:
                missing.append({"section": section, "atoms": list(ids), "types": list(types), "function": function, "reason": str(exc)})
                return
            except AmbiguousParameter as exc:
                ambiguous.append({"section": section, "atoms": list(ids), "types": list(types), "function": function, "reason": str(exc)})
                return
        for record in records:
            record_id = record_ids.get(record)
            if record_id is None:
                record_id = record.record_id
                record_ids[record] = record_id
                parameter_records[record_id] = record.to_dict()
            interactions[section].append({"atoms": list(ids), "function": record.function,
                                          "parameters": list(record.parameters),
                                          "parameter_id": record_id,
                                          "explicit_zero": record.explicit_zero})

    for section in ("bonds", "angles", "propers"):
        for ids in graph[section]:
            emit(section, ids)
    improper_list = []
    seen_impropers = set()
    for value in impropers or ():
        if isinstance(value, Mapping):
            ids = tuple(_integer(x, "improper atom") for x in value["atoms"])
            function = _integer(value["function"], "function") if "function" in value else None
        else:
            ids = tuple(_integer(x, "improper atom") for x in value)
            function = None
        if len(ids) != 4 or len(set(ids)) != 4 or any(x < 0 or x >= len(atom_rows) for x in ids):
            raise ValueError("invalid ordered improper quadruple")
        if ids in seen_impropers:
            raise ValueError("duplicate ordered improper quadruple")
        seen_impropers.add(ids)
        improper_list.append(ids)
        emit("impropers", ids, function)
    if set(override_map) - seen_overrides:
        raise ValueError("an override does not correspond to a requested graph/improper term")
    total_charge = math.fsum(a["charge"] for a in atom_rows)
    component_charges = [math.fsum(atom_rows[i]["charge"] for i in comp) for comp in graph["components"]]
    charge_tolerance = _finite(charge_tolerance, "charge tolerance")
    if charge_tolerance < 0:
        raise ValueError("negative charge tolerance")
    if expected_total_charge is not None:
        expected_total_charge = _finite(expected_total_charge, "expected total charge")
        if abs(total_charge - expected_total_charge) > charge_tolerance:
            blockers.append("assigned_charge_disagrees_with_expected_total")
    else:
        blockers.append("expected_total_charge_unspecified")
    if not charge_provenance:
        blockers.append("charge_provenance_unspecified")
    if impropers is None or not improper_policy:
        blockers.append("improper_assignment_policy_unspecified")
    if missing:
        blockers.append("missing_numeric_parameters")
    if ambiguous:
        blockers.append("ambiguous_numeric_parameters")
    if positions is None:
        blockers.append("coordinates_not_supplied")
    coverage = {"required": {**{s: len(graph[s]) for s in ("bonds", "angles", "propers")},
                             "impropers": len(improper_list)},
                "emitted_terms": {s: len(interactions[s]) for s in SECTIONS},
                "explicit_zero_terms": {s: sum(x["explicit_zero"] for x in interactions[s]) for s in SECTIONS},
                "omitted_propers": len(omitted), "missing": missing, "ambiguous": ambiguous,
                "complete": not missing and not ambiguous and impropers is not None and bool(improper_policy)}
    return {"schema": MODEL_SCHEMA, "units": dict(UNITS), "settings": merged_settings,
            "atoms": atom_rows, "positions_nm": positions, "box_nm": box_nm,
            "interactions": interactions, "parameter_records": parameter_records,
            "exclusions": [list(x) for x in graph["exclusions"]],
            "pairs14": [{"atoms": list(x), "scale_lj": merged_settings["fudge_lj"],
                         "scale_qq": merged_settings["fudge_qq"]} for x in graph["pairs14"]],
            "charge": {"policy": "explicit_per_atom_no_adjustment", "total_e": total_charge,
                       "component_charges_e": component_charges,
                       "expected_total_e": expected_total_charge, "tolerance_e": charge_tolerance,
                       "provenance": deepcopy(charge_provenance)},
            "improper_policy": improper_policy, "omitted_propers": list(omitted.values()),
            "coverage": coverage, "parameter_coverage_complete": coverage["complete"],
            "blockers": blockers, "forcefield_ready": False, "md_ready": False,
            "validation": {"engine_energy_force_validated": False, "physical_validation": "not_performed"},
            "provenance": {"library": deepcopy(library.provenance), **deepcopy(dict(provenance or {}))}}
