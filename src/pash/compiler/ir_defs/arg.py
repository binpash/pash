from __future__ import annotations
from shasta.ast_node import ArgChar, CArgChar, EArgChar, QArgChar
from util import format_arg_chars, string_to_carg_char_list, log


class Arg:
    arg_char_list: "list[ArgChar]"

    def __init__(self, arg_char_list: "list[ArgChar]"):
        assert not isinstance(arg_char_list, Arg)
        for arg_char in arg_char_list:
            assert isinstance(arg_char, ArgChar)
        self.arg_char_list = arg_char_list

    def __repr__(self):
        return format_arg_chars(self.arg_char_list)

    def to_unquoted_string(self) -> str | None:
        """Return statically known word text without shell quote delimiters.

        Literal, escaped, and recursively quoted characters are supported.
        Dynamic or unknown argument nodes return None; this method does not
        perform variable, command, or arithmetic expansion.
        """
        def format_unquoted(arg_chars: list[ArgChar]) -> str | None:
            parts = []
            for arg_char in arg_chars:
                if isinstance(arg_char, QArgChar):
                    inner = format_unquoted(arg_char.arg)
                    if inner is None:
                        return None
                    parts.append(inner)
                elif isinstance(arg_char, (CArgChar, EArgChar)):
                    parts.append(arg_char.format())
                else:
                    return None
            return "".join(parts)

        return format_unquoted(self.arg_char_list)

    def __eq__(self, other):
        if isinstance(other, Arg):
            return self.arg_char_list == other.arg_char_list
        log(
            "Warning: Comparing Arg:",
            self,
            "with a non Arg argument:",
            other,
            "of type:",
            type(other),
        )
        return False

    def opt_serialize(self):
        return self.__repr__()

    def to_ast(self):
        return self.arg_char_list

    def concatenate(self, other):
        space = [CArgChar(32)]  # space
        self.arg_char_list.extend(space)
        self.arg_char_list.extend(other.arg_char_list)

    @staticmethod
    def string_to_arg(string: str) -> Arg:
        return Arg(string_to_carg_char_list(string))
