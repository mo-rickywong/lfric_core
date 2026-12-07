##############################################################################
# (c) Crown copyright 2024 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some of the content of this file has been produced with the assistance of
# Met Office GitHub Copilot Business.
# - Met Office GitHub Copilot Business (GPT-6 Luna); PR: EaveMeshes (branch)
##############################################################################
"""
Command line interface for Ploterator
"""
import os
import re
from argparse import ArgumentParser, ArgumentTypeError

from ploterator import __version__
from ploterator.gui import gui


def opengl_version(text: str) -> str:
    """Check that an OpenGL version is of the form X.X, such as 3.3."""
    if not re.fullmatch(r'\d+\.\d+', text):
        raise ArgumentTypeError(
            "'{0}' is not a version of the form X.X".format(text))
    return text


def entry_point() -> int:
    description = "Quick visualisation tool using GeoVista."
    parser = ArgumentParser(prog='ploterator',
                            description=description,
                            add_help=False)
    parser.add_argument('-help', '-h', '--help', action='help',
                        help="Print this help and exit.")
    parser.add_argument('-version', action='version',
                        version='%(prog)s ' + __version__)
    parser.add_argument('-mesaGL', '--mesaGL', metavar='X.X',
                        type=opengl_version,
                        help="Override the OpenGL version reported by Mesa, "
                             "for systems that report less than 3.3 "
                             "(for example 3.3).")
    parser.add_argument('-threads', '--threads', metavar='N', type=int,
                        help="Number of threads Mesa uses for software "
                             "rendering (llvmpipe). Only helps on systems "
                             "without a GPU.")
    parser.add_argument('--two-windows', action='store_true',
                        help="Show the plot in its own window instead of "
                             "beside the controls.")
    parser.add_argument('netcdf_file',
                        help="NetCDF file to be read")
    arguments = parser.parse_args()
    if arguments.mesaGL is not None:
        # Mesa reads this when the first OpenGL context is created.
        os.environ['MESA_GL_VERSION_OVERRIDE'] = arguments.mesaGL
    if arguments.threads is not None:
        if arguments.threads < 1:
            parser.error('--threads must be at least 1')
        os.environ['LP_NUM_THREADS'] = str(arguments.threads)
    gui(arguments.netcdf_file, single_window=not arguments.two_windows)
    return 0  # GUI doesn't provide a return code.


if __name__ == '__main__':
    entry_point()
