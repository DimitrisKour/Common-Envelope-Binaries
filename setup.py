"""Build the optional thesis integrators with python setup.py build_ext --inplace."""
import sys
from setuptools import Extension, setup

extensions = []
if "build_ext" in sys.argv:
    import numpy as np
    from Cython.Build import cythonize

    extension = Extension("common_envelope.ode_integrators",
                          ["src/common_envelope/ode_integrators.pyx"],
                          include_dirs=[np.get_include()])
    extensions = cythonize([extension], language_level=3)

setup(ext_modules=extensions)
