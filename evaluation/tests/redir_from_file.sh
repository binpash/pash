#!/bin/bash
## A parallelizable pipeline whose input comes from an input redirection (`< file`), which PaSh
## must attach to the first command's standard input (see redir_to_file.sh for why this is tested).
tr A-Z a-z < $IN | grep 'the'
