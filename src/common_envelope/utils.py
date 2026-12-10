"""Compatibility imports for the thesis notebooks and figure recipes."""
import os
import sys
import pickle
import time
import numpy as np
import scipy.signal as signal
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
# from scipy.signal import savgol_filter

from .constants import *
from .integrators import *
from .diagnostics import *
from .plotting import *
from .storage import *

# The original notebooks expect the thesis style after importing utils.
mpl.rcParams.update(rcparams)
