#!/bin/sh
set -e
python3 MakeDef.py
"$1" -e namelist_cg.def
