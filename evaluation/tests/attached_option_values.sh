#!/bin/bash
## Options written with their value attached (`cut -c1-3`, `head -5`, `head -n5`). PaSh's parser
## used to stop at such a word and take it for an input file, so the command lost its standard input
## and the whole region ran as plain bash. Most scripts in the wild are written this way.
cat $IN | tr -cs A-Za-z '\n' | tr A-Z a-z | cut -c1-3 | sort | uniq -c | sort -rn | head -5
cat $IN | tr A-Z a-z | grep 'the' | head -n5
