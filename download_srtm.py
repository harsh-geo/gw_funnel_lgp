import os
import zipfile
import glob
try:
    # pyrefly: ignore [missing-import]
    import earthaccess
except ImportError:
    print("Please install required packages first:")
    print("pip install earthaccess")
    exit(1)

# 1. Authenticate with NASA Earthdata
print("Authenticating with NASA Earthdata...")
earthaccess.login(strategy="interactive")

# 2. Define search parameters for SRTM
# SRTMGL3 is the 90m (3 arc-second) resolution global digital elevation model.
# (You could also use SRTMGL1 for 30m, but 90m is plenty for a 5km downscaling target).
short_name = "SRTMGL3" 
version = "003" 

# Bounding box for Lower Ganga Basin [lon_min, lat_min, lon_max, lat_max]
bbox = (85.0, 21.0, 90.5, 28.0)

print(f"\nSearching for {short_name} v{version} elevation data...")

# 3. Search for data granules (SRTM is static, so no temporal parameter)
results = earthaccess.search_data(
    short_name=short_name,
    version=version,
    bounding_box=bbox
)

if not results:
    print("No data found for the specified parameters.")
    exit(0)

print(f"Found {len(results)} SRTM tiles.")

# 4. Download data
temp_dir = "data/raw/srtm_temp"
os.makedirs(temp_dir, exist_ok=True)

print(f"\nDownloading tiles to {temp_dir}...")
# Earthaccess will download the files (usually as .hgt.zip files)
earthaccess.download(results, temp_dir)

print(f"\nExtracting ZIP files...")
# SRTM tiles often come zipped. Let's unzip them for GDAL.
zip_files = glob.glob(os.path.join(temp_dir, "*.zip"))
for zip_file in zip_files:
    with zipfile.ZipFile(zip_file, 'r') as zip_ref:
        zip_ref.extractall(temp_dir)
    # Remove the zip file after extraction to save space
    os.remove(zip_file)

print(f"\nSuccess! SRTM tiles downloaded and extracted to {temp_dir}.")
print("You can now run process_srtm.sh in WSL/Ubuntu to mosaic and calculate slope.")
