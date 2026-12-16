from shasta.ast_node import RedirectionNode, FileRedirNode
from ir_defs.arg import Arg
from util import make_kv, UnparallelizableError

class Redirection:
    def __init__(self, redirection: RedirectionNode):
        ## TODO: Support all redirections
        if not isinstance(redirection, FileRedirNode) or redirection.redir_type not in [
            "To",
            "From",
        ]:
            raise NotImplementedError(redirection)

        self.redir_type = redirection.NodeName
        self.redir_subtype = redirection.redir_type
        self.stream_id = redirection.fd
        self.file_arg = Arg(redirection.arg)

        # log(redirection)

    def __repr__(self):
        return "({}, {}, {}, {})".format(
            self.redir_type, self.redir_subtype, self.stream_id, self.file_arg
        )

    def to_ast(self):
        redir = make_kv(
            self.redir_type,
            [self.redir_subtype, self.stream_id, self.file_arg.to_ast()],
        )
        return redir

    def is_to_file(self):
        return self.redir_type == "File" and self.redir_subtype == "To"

    def fd_number(self):
        ## shasta represents the file descriptor as ("fixed", n) for `n> file`
        ## or ("var", name) for `{name}> file`; the old libdash parser gave the bare n.
        ## stream_id keeps shasta's form, since to_ast() must return it unchanged.
        fd = self.stream_id
        if isinstance(fd, (tuple, list)) and len(fd) == 2 and fd[0] == "fixed":
            return fd[1]
        return fd

    def is_for_stdout(self):
        return self.fd_number() == 1

    def is_from_file(self):
        return self.redir_type == "File" and self.redir_subtype == "From"

    def is_for_stdin(self):
        return self.fd_number() == 0
