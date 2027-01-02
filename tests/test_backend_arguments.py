"""Guard the backends against accepting an argument and dropping it.

An interactive backend that ignored ``loc``, ``fontweight``, the panel it was
given or ``capsize`` drew a wrong figure and raised nothing, and no test of the
other backends could notice.
"""

import ast
import inspect
import textwrap
import typing

import pytest

from pylocuszoom.backends import BUILTIN_BACKENDS, base, get_backend

_CONTRACT = [name for name in vars(base.PlotBackend) if not name.startswith("_")]


def _advisory(method_name: str) -> set[str]:
    """Return the arguments the protocol types as ``Advisory``."""
    hints = typing.get_type_hints(
        getattr(base.PlotBackend, method_name),
        localns={"HoverData": object, "LegendEntry": object},
        include_extras=True,
    )
    return {
        name
        for name, hint in hints.items()
        if "advisory" in getattr(hint, "__metadata__", ())
    }


def _unread(method) -> set[str]:
    """Return the arguments the body of ``method`` never reads."""
    (function,) = ast.parse(textwrap.dedent(inspect.getsource(method))).body
    read = {
        node.id
        for statement in function.body
        for node in ast.walk(statement)
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load)
    }
    return set(inspect.signature(method).parameters) - read - {"self"}


@pytest.mark.parametrize("backend_name", BUILTIN_BACKENDS)
@pytest.mark.parametrize("method_name", _CONTRACT)
def test_backend_reads_every_argument_it_accepts(backend_name, method_name):
    method = getattr(type(get_backend(backend_name)), method_name)
    dropped = _unread(method) - _advisory(method_name)

    assert not dropped, (
        f"{method.__qualname__} in {method.__module__} accepts {sorted(dropped)} "
        "and ignores it. Draw with it. If the library has no equivalent, type the "
        "argument Advisory[...] on PlotBackend in backends/base.py and say why there."
    )


@pytest.mark.parametrize("method_name", _CONTRACT)
def test_some_backend_honours_each_advisory_argument(method_name):
    """An advisory argument that every backend ignores is dead: remove it."""
    backends = [type(get_backend(name)) for name in BUILTIN_BACKENDS]
    dead = set.intersection(
        *(_unread(getattr(backend, method_name)) for backend in backends)
    )

    assert not dead, (
        f"no backend uses {sorted(dead)} of {method_name}; "
        "delete it from PlotBackend and from every backend"
    )
