import os
import sys
import pickle
import numpy as np

def save_data_to_file(data_dict, folder_name, file_name):
    
    """
    Save data dictionary to a pickle file in the specified folder.

    Args:
        data_dict (dict): Dictionary containing the data to be saved.
        folder_name (str): Name of the folder to save the data file.
        file_name (str): Name of the file to be saved.
    """
    
    # Create a directory if it doesn't exist
    if not os.path.exists(folder_name):
        os.makedirs(folder_name)

    # Define the file path
    file_path = os.path.join(folder_name, file_name)

    # Write the data to the file
    with open(file_path, "wb") as f:
        pickle.dump(data_dict, f)

    print(f"Data saved to {file_path} successfully.")

def load_data_from_file(folder_name, file_name):
    """
    Load data from a pickle file and return the lists as NumPy arrays.

    Args:
        folder_name (str): Name of the folder containing the data file.
        file_name (str): Name of the file to be loaded.

    Returns:
        tuple: A tuple containing t, r, phi, vr, and vphi as NumPy arrays.
    """
    
    # Define the file path
    file_path = os.path.join(folder_name, file_name)

    # Read the data from the file
    with open(file_path, "rb") as f:
        data_dict = pickle.load(f)

    # Convert dictionary items to a list of tuples
    items = list(data_dict.items())

    # Retrieve the elements using indexing
    t = np.array(items[0][1])
    r = np.array(items[1][1])
    phi = np.array(items[2][1])
    vr = np.array(items[3][1])
    vphi = np.array(items[4][1])

    return t, r, phi, vr, vphi

def save_strains(f_values, hc_values, block_index, folder_name='strains', file_name=None):
    # Prepare the data to save
    data_to_save = {
        'frequencies': f_values,
        'characteristic_strains': hc_values
    }
    
    # Create the folder if it doesn't exist
    os.makedirs(folder_name, exist_ok=True)
    
    # Define the filename
    if file_name is None:
        file_name = f"{block_index:02d}.pkl"  # Format block_index as two digits

    # Save the data to a .pkl file
    file_path = os.path.join(folder_name, file_name)
    with open(file_path, 'wb') as f:
        pickle.dump(data_to_save, f)
    
    print(f"Saved data for block {block_index} to {file_path}")

def load_strains(folder_name, file_name):
    # Construct the full path to the .pkl file
    file_path = f"{folder_name}/{file_name}"
    
    # Load the data from the .pkl file
    with open(file_path, 'rb') as f:
        data = pickle.load(f)
    
    # Unpack the frequencies and characteristic strains
    f_values = data['frequencies']
    hc_values = data['characteristic_strains']
    
    return f_values, hc_values
