# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Build the native extension with Curupixá."""

import os
from pathlib import Path
import shlex
import subprocess
import sys

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext


SOURCE = Path(__file__).resolve().parent


class CMakeBuild(build_ext):
    def build_extension(self, extension):
        output = Path(self.get_ext_fullpath(extension.name)).resolve()
        build = Path(self.build_temp).resolve() / extension.name
        config = "Debug" if self.debug else "Release"
        subprocess.run(
            ["cmake", "-S", str(SOURCE), "-B", str(build),
             *shlex.split(os.environ.get("CMAKE_ARGS", "")),
             f"-DCMAKE_BUILD_TYPE={config}", f"-DPython3_EXECUTABLE={sys.executable}",
             f"-DGENEFAM_PYTHON_OUTPUT_DIR={output.parent}",
             f"-DGENEFAM_PYTHON_SUFFIX={output.name.removeprefix('_treesignalc')}"],
            check=True,
        )
        command = ["cmake", "--build", str(build), "--config", config,
                   "--target", "_treesignalc"]
        if self.parallel or "CMAKE_BUILD_PARALLEL_LEVEL" not in os.environ:
            command.extend(("--parallel", str(self.parallel or 2)))
        subprocess.run(command, check=True)


setup(ext_modules=[Extension("treesignal._treesignalc", sources=[])],
      cmdclass={"build_ext": CMakeBuild})
