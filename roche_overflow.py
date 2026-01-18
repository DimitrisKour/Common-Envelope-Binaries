from utils import *
from mass_transfer import *

saver = FigureSaver()
folder_name = "critial separations"

mwd_values = [0.5, 1.0, 1.44]   # Msun (example: 0.5, 1.0, near-Chandrasekhar limit)
mms_grid = np.linspace(0.1, 10.0, 1000)  # main-sequence companion masses to explore

# ----------------------------------------------------------
# 1. Combined plot
# ----------------------------------------------------------

# compute lists of mms and a for each WD
mms_array_list = []
a_array_list   = []
x_lobe_vals = []

for mwd in mwd_values:
    # your function that computes (mms_array, a_array) for each WD mass
    mms_vals, a_vals, x_lobe_vals = critical_separations_for_mwd(mwd, mms_grid)
    mms_array_list.append(mms_vals)
    a_array_list.append(a_vals)

# produce combined figure
fig = plot_critical_separation(mwd_values, mms_array_list, a_array_list)

# save & close
saver.save_last_figure(folder_name)
plt.close(fig)

# ----------------------------------------------------------
# 2. Individual plots per WD mass
# ----------------------------------------------------------

for i, mwd in enumerate(mwd_values):
    
    mms_vals = mms_array_list[i]
    a_vals   = a_array_list[i]
    
    fig = plot_critical_separation_single(mwd, mms_vals, a_vals)
    
    saver.save_last_figure(folder_name)
    plt.close(fig)