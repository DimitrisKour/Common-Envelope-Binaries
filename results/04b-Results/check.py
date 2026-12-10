# check.py
filename = "04b - 02.pkl"

try:
    with open(filename, "rb") as f:
        content = f.read(100)  # read first 100 bytes
    print(f"First 100 bytes of {filename}:")
    print(content)
except FileNotFoundError:
    print(f"File {filename} not found.")
except Exception as e:
    print(f"Error reading {filename}: {e}")

