from pathlib import Path
import sys

import pytest
from shasta.ast_node import AArgChar, BArgChar, CArgChar, EArgChar, QArgChar, VArgChar

COMPILER_DIR = Path(__file__).resolve().parents[1] / "src" / "pash" / "compiler"
sys.path.insert(0, str(COMPILER_DIR))

from ir_defs.arg import Arg  # noqa: E402


def literal(value: str):
    return [CArgChar(ord(char)) for char in value]


def test_unquoted_literal_is_preserved():
    arg = Arg(literal("s/d/x/"))
    assert arg.to_unquoted_string() == "s/d/x/"
    assert repr(arg) == "s/d/x/"


def test_double_quoted_literal_loses_only_quote_delimiters():
    arg = Arg([QArgChar(literal("s/d/x/"))])
    assert arg.to_unquoted_string() == "s/d/x/"
    assert repr(arg) == '"s/d/x/"'


def test_partially_quoted_word_is_joined():
    arg = Arg([QArgChar(literal("s/")), *literal("d/"), QArgChar(literal("x/"))])
    assert arg.to_unquoted_string() == "s/d/x/"


def test_nested_quoted_word_is_unwrapped_recursively():
    arg = Arg([QArgChar([QArgChar(literal("s/d/x/"))])])
    assert arg.to_unquoted_string() == "s/d/x/"


def test_escaped_literal_is_returned_as_text():
    arg = Arg([EArgChar(ord("*")), *literal("abc")])
    assert arg.to_unquoted_string() == "*abc"


def test_empty_word_is_known():
    assert Arg([]).to_unquoted_string() == ""
    assert Arg([QArgChar([])]).to_unquoted_string() == ""


@pytest.mark.parametrize(
    "dynamic_char",
    [
        VArgChar("Normal", False, "TOOL", []),
        BArgChar(None),
        AArgChar([]),
    ],
    ids=["variable", "command-substitution", "arithmetic-expansion"],
)
def test_dynamic_argument_nodes_are_unknown(dynamic_char):
    assert Arg([dynamic_char]).to_unquoted_string() is None


def test_dynamic_argument_inside_quotes_is_unknown():
    arg = Arg([QArgChar([VArgChar("Normal", False, "TOOL", [])])])
    assert arg.to_unquoted_string() is None


def test_dynamic_argument_after_literal_is_unknown():
    arg = Arg([*literal("prefix"), VArgChar("Normal", False, "TOOL", [])])
    assert arg.to_unquoted_string() is None
