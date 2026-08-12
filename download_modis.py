import os
try:
    # pyrefly: ignore [missing-import]
    import earthaccess
except ImportError:
    print("Please install required packages first:")
    print("pip install earthaccess")
    exit(1)

# 1. Authenticate with NASA Earthdata
# This will use the same Earthdata login as your GLDAS script.
print("Authenticating with NASA Earthdata...")
earthaccess.login(strategy="interactive")

# 2. Define search parameters
# MOD13C2 is the MODIS/Terra Vegetation Indices Monthly L3 Global 0.05Deg CMG
# It provides monthly NDVI and EVI at ~5.6km resolution, already in Lat/Lon (WGS84) projection.
# This makes it much easier to use than the 1km MOD13A3 (which is in Sinusoidal projection).
short_name = "MOD13C2" 
version = "061" # Current MODIS version

# Bounding box for Lower Ganga Basin [lon_min, lat_min, lon_max, lat_max]
bbox = (85.0, 21.0, 90.5, 28.0)

# Date range: Covering your baseline period and beyond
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
temp_dir = "data/raw/modis_temp"
os.makedirs(temp_dir, exist_ok=True)

print(f"\nDownloading granules to {temp_dir}...")
# The MODIS data will be downloaded as HDF4 (.hdf) files.
earthaccess.download(results, temp_dir)

print(f"\nSuccess! Granules downloaded to {temp_dir}.")
print("You can process these HDF4 files using tools like GDAL or rasterio in Python to extract the NDVI band ('CMG 0.05 Deg Monthly NDVI').")
