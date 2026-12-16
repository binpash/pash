#!/bin/bash
## A parallelizable pipeline whose output is redirected to a file. PaSh must attach the file to
## the pipeline's standard output; when it does not recognise the redirection, the whole region
## silently runs as plain bash (with the right output), which only --assert_compiler_success catches.
cat $IN | tr A-Z a-z | grep 'the' > "$REDIR_OUT"
cat "$REDIR_OUT"
