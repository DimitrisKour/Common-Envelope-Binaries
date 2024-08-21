from setuptools import setup
from Cython.Build import cythonize
import numpy

setup(
    ext_modules = cythonize("ode_integrators.pyx", language_level="3"),
    include_dirs=[numpy.get_include()],
)

# To build the extension, you would run:
# python setup.py build_ext --inplace