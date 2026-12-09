"""Build the LOGAN package."""

import shutil

import setuptools
from setuptools.command.build_py import build_py


class BuildPy(build_py):
    """Preserve executable permissions of bundled Python scripts."""

    def build_module(
        self, module: str, module_file: str, package: str | list[str] | tuple[str, ...]
    ) -> tuple[str, int]:
        """Copy a Python module and retain its source permissions."""
        output, copied = super().build_module(module, module_file, package)
        if not self.dry_run:
            shutil.copymode(module_file, output)
        return output, copied


if __name__ == "__main__":
    setuptools.setup(cmdclass={"build_py": BuildPy})
