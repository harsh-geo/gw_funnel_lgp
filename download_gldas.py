import os
try:
    # pyrefly: ignore [missing-import]
    import earthaccess
except ImportError:
    print("Please install required packages first:")
    print("pip install earthaccess")
    exit(1)

# 1. Authenticate with NASA Earthdata
# This will prompt you for your Earthdata login (https://urs.earthdata.nasa.gov/)
# If you don't have an account, it's free to create one.
print("Authenticating with NASA Earthdata...")
earthaccess.login(strategy="interactive")

# 2. Define search parameters
# We are downloading GLDAS Noah Land Surface Model L4 monthly 0.25 x 0.25 degree V2.1
short_name = "GLDAS_NOAH025_M" 
version = "2.1"

# Bounding box for Lower Ganga Basin [lon_min, lat_min, lon_max, lat_max]
# We expand the MATLAB bounding box slightly (21.5-27.5N, 85.5-89.9E) to ensure safe interpolation
bbox = (85.0, 21.0, 90.5, 28.0)

# Date range: Covering the baseline period (2004-2009) and beyond
date_range = ("2004-01-01", "2023-12-31")

print(f"\nSearching for {short_name} v{version} data from {date_range[0]} to {date_range[1]}...")

# 3. Search for data granules
results = earthaccess.search_data(
    short_name=short_name,
    version=version,
    bounding_box=bbox,
    temporal=date_range
)

if not results:
    print("No data found for the specified parameters.")
    exit(0)

print(f"Found {len(results)} granules (months) of data.")

# 4. Download data
temp_dir = "data/raw/gldas_temp"
os.makedirs(temp_dir, exist_ok=True)

print(f"\nDownloading granules to {temp_dir}...")
earthaccess.download(results, temp_dir)

print(f"\nSuccess! Granules downloaded to {temp_dir}.")
print("You can now run the process_gldas.sh script in your Ubuntu/WSL environment to merge and crop the data.")
