#!/bin/bash

# process_modis.sh
# This script uses GDAL to extract the NDVI subdataset from MODIS HDF4 files,
# crops it to the target bounding box, and merges them into a single NetCDF file.
# It should be run in an Ubuntu/WSL environment where GDAL is installed.

# Ensure we exit if any command fails
set -e

TEMP_DIR="data/raw/modis_temp"
FINAL_OUTPUT="data/raw/modis_ndvi.nc"

# Bounding Box (Expanded slightly for interpolation)
# format for gdalwarp: xmin ymin xmax ymax
BBOX="85.0 21.0 90.5 28.0"

echo "========================================="
echo " Starting MODIS Preprocessing with GDAL  "
echo "========================================="

# 1. Check if GDAL is installed
if ! command -v gdal_translate &> /dev/null
then
    echo "Error: GDAL could not be found."
    echo "Please install it by running: sudo apt-get install gdal-bin"
    exit 1
fi

# 2. Check if temp directory exists and has files
if [ ! -d "$TEMP_DIR" ] || [ -z "$(ls -A $TEMP_DIR/*.hdf 2>/dev/null)" ]; then
    echo "Error: Directory $TEMP_DIR is empty or does not exist."
    echo "Please run download_modis.py first to fetch the data."
    exit 1
fi

echo "Processing files from $TEMP_DIR..."
PROCESSED_DIR="$TEMP_DIR/processed"
mkdir -p "$PROCESSED_DIR"

# 3. Extract and crop each HDF file
for file in $TEMP_DIR/*.hdf; do
    basename=$(basename "$file" .hdf)
    
    # The subdataset name for MOD13C2 NDVI
    # Correct GDAL subdataset format for v061:
    SDS_NAME="HDF4_EOS:EOS_GRID:\"$file\":MOD_Grid_monthly_CMG_VI:CMG 0.05 Deg Monthly NDVI"
    
    echo "Cropping and translating $basename..."
    # -t_srs EPSG:4326 ensures lat/lon projection
    # -te xmin ymin xmax ymax applies the bounding box
    gdalwarp -t_srs EPSG:4326 -te $BBOX -of netCDF "$SDS_NAME" "$PROCESSED_DIR/${basename}.nc" -q
done

# 4. Merge all processed NetCDF files into a single temporal file
echo "Merging files into $FINAL_OUTPUT..."
if command -v cdo &> /dev/null; then
    # CDO is best for creating a proper time dimension in NetCDF
    cdo mergetime $PROCESSED_DIR/*.nc "$FINAL_OUTPUT"
else
    # Fallback to GDAL if CDO isn't available (creates a multi-band NetCDF where bands = time steps)
    echo "CDO not found. Building VRT and converting to multi-band NetCDF instead..."
    gdalbuildvrt -separate "$PROCESSED_DIR/merged.vrt" $PROCESSED_DIR/*.nc
    gdal_translate -of netCDF "$PROCESSED_DIR/merged.vrt" "$FINAL_OUTPUT"
fi

echo "Successfully created final merged file: $FINAL_OUTPUT"

# 5. Clean up temporary files
echo "Cleaning up temporary files..."
rm -rf "$TEMP_DIR"
echo "Cleanup complete."

echo "========================================="
echo " Preprocessing Finished Successfully!    "
echo "========================================="
