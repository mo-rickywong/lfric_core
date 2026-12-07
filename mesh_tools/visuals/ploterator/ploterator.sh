#!/bin/sh
##############################################################################
# (c) Crown copyright 2024 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some of the content of this file has been produced with the assistance of
# Met Office GitHub Copilot Business.
# - Met Office GitHub Copilot Business (GPT-6 Luna); PR: EaveMeshes (branch)
##############################################################################
#
# Systems with an older Mesa may need the reported OpenGL version raising, for
# example: ploterator.sh --mesaGL 3.3 file.nc
#

this_dir=$(dirname "$0")
source_dir=$(readlink -f "$this_dir/..")
export PYTHONPATH="${PYTHONPATH:+$PYTHONPATH:}$source_dir"
if command -v module >/dev/null 2>&1; then
    module load scitools
fi
exec python3 -m ploterator.cli "$@"
