'''
PYGAMD - Python GPU-Accelerated Molecular Dynamics Software
VERSION 1
COPYRIGHT
	PYGAMD Copyright (c) (2025) You-Liang Zhu
LICENSE
	This program is a free software: you can redistribute it and/or
	modify it under the terms of the GNU General Public License.
	This program is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANT ABILITY or FITNESS FOR A PARTICULAR PURPOSE.
	See the General Public License v3 for more details.
	You should have received a copy of the GNU General Public License
	along with this program. If not, see <http://www.gnu.org/licenses/>.
DISCLAIMER
	The authors of PYGAMD do not guarantee that this program and its
	derivatives are free from error. In no event shall the copyright
	holder or contributors be liable for any indirect, incidental,
	special, exemplary, or consequential loss or damage that results
	from its use. We also have no responsibility for providing the
	service of functional extension of this program to general users.
USER OBLIGATION
	If any results obtained with PyGAMD are published in the scientific
	literature, the users have an obligation to distribute this program
	and acknowledge our efforts by citing the paper "J. Xu, S. Guo, M. Zhen,
	Z. Yu, Y. Zhu, G. Milano, and Z. Lu, PyGAMD: Python graphics processing
	unit accelerated molecular dynamics software, MGE Adv. 2025, 3, e70019"
	in their article.
CORRESPONDENCE
	Dr. You-Liang Zhu
	Email: ylzhu@pygamd.com

Small, strict GROMACS parameter-file preprocessor (no external executable).'''
from pathlib import Path
import re


def fail(source, message):
    raise ValueError('%s: %s' % (source, message))


def preprocess(paths, include_dirs=(), defines=None):
    """Yield (source, text); expand object macros and conditional includes.

    Supports #include, #define, #undef, #ifdef, #ifndef, #else, #endif and
    continued lines. Unsupported directives fail, never silently disappear.
    Macro state is local to one reader and shared between its input files.
    """
    macros = {str(k): str(v).split() if v is not None else []
              for k, v in (defines or {}).items()}
    dirs = tuple(Path(p).resolve() for p in include_dirs)

    def expand(tokens, source, trail=()):
        result = []
        for token in tokens:
            if token not in macros:
                result.append(token)
            else:
                if token in trail or len(trail) >= 64:
                    fail(source, 'Recursive macro expansion: '+token)
                result.extend(expand(macros[token], source, trail+(token,)))
        return result

    def read(path, stack=()):
        path = Path(path).resolve()
        if path in stack or len(stack) >= 64:
            fail(path, 'Recursive #include: '+str(path))
        try:
            lines = path.read_text(encoding='utf-8-sig').splitlines()
        except OSError as exc:
            fail(path, str(exc))
        conditions, active = [], True
        pending, start = '', 0
        for number, original in enumerate(lines, 1):
            line = original.split(';', 1)[0].strip()
            if not pending:
                start = number
            if line.endswith('\\'):
                pending += line[:-1]+' '
                continue
            line, pending = pending+line, ''
            source = '%s:%d' % (path, start)
            if not line:
                continue
            if line.startswith('#'):
                parts = line[1:].strip().split(None, 1)
                if not parts:
                    fail(source, 'Empty preprocessor directive')
                directive, arg = parts[0], parts[1] if len(parts) == 2 else ''
                if directive in ('ifdef', 'ifndef'):
                    if not re.fullmatch(r'[A-Za-z_]\w*', arg):
                        fail(source, 'Expected one macro name after #'+directive)
                    test = arg in macros
                    if directive == 'ifndef':
                        test = not test
                    conditions.append((active, test, False))
                    active = active and test
                elif directive == 'else':
                    if arg or not conditions or conditions[-1][2]:
                        fail(source, 'Unmatched or duplicate #else')
                    parent, test, _ = conditions[-1]
                    conditions[-1] = (parent, test, True)
                    active = parent and not test
                elif directive == 'endif':
                    if arg or not conditions:
                        fail(source, 'Unmatched #endif')
                    active = conditions.pop()[0]
                elif directive not in ('include', 'define', 'undef'):
                    fail(source, 'Unsupported #'+directive+'; preprocess this file with gmx grompp first')
                elif not active:
                    continue
                elif directive == 'define':
                    tokens = arg.split()
                    if not tokens or not re.fullmatch(r'[A-Za-z_]\w*', tokens[0]):
                        fail(source, 'Only object-like #define macros are supported')
                    macros[tokens[0]] = tokens[1:]
                elif directive == 'undef':
                    if not re.fullmatch(r'[A-Za-z_]\w*', arg):
                        fail(source, 'Expected one macro name after #undef')
                    macros.pop(arg, None)
                else:
                    arg = ' '.join(expand(arg.split(), source))
                    match = re.fullmatch(r'"([^"]+)"|<([^>]+)>', arg)
                    if not match:
                        fail(source, 'Expected #include "file" or <file>')
                    name = next(x for x in match.groups() if x is not None)
                    target = next((base/name for base in (path.parent, *dirs)
                                   if (base/name).is_file()), None)
                    if target is None:
                        fail(source, 'Include file not found: '+name)
                    yield from read(target, stack+(path,))
            elif active:
                yield source, ' '.join(expand(line.split(), source))
        if pending:
            fail(path, 'Unfinished line continuation')
        if conditions:
            fail(path, 'Unclosed #ifdef/#ifndef')

    for path in paths:
        yield from read(path)
