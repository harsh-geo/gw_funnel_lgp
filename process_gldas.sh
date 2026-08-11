#!/bin/bash

# process_gldas.sh
# This script uses CDO to merge, crop, and extract variables from the raw GLDAS NetCDF files.
# It should be run in an Ubuntu environment where CDO is installed.

# Ensure we exit if any command fails
set -e

# Parameters
TEMP_DIR="data/raw/gldas_temp"
FINAL_OUTPUT="data/raw/gldas_noah.nc"

# Variables to keep
VARIABLES="SoilMoi0_10cm_inst,SoilMoi10_40cm_inst,SoilMoi40_100cm_inst,SoilMoi100_200cm_inst,CanopInt_inst,SWE_inst"

# Bounding Box (Expanded slightly for interpolation)
# format: lon_min,lon_max,lat_min,lat_max
BBOX="85.0,90.5,21.0,28.0"

echo "========================================="
echo " Starting GLDAS Preprocessing with CDO "
echo "========================================="

# 1. Check if CDO is installed
if ! command -v cdo &> /dev/null
then
    echo "Error: CDO could not be found."
    echo "Please install it by running: sudo apt-get install cdo"
    exit 1
fi

# 2. Check if temp directory exists and has files
if [ ! -d "$TEMP_DIR" ] || [ -z "$(ls -A $TEMP_DIR/*.nc4 2>/dev/null)" ]; then
    echo "Error: Directory $TEMP_DIR is empty or does not exist."
    echo "Please run download_gldas.py first to fetch the data."
    exit 1
fi

echo "Processing files from $TEMP_DIR..."

# 3. Run the CDO chain command
echo "Running CDO commands: mergetime -> selvar -> sellonlatbox"
cdo sellonlatbox,$BBOX -selvar,$VARIABLES -mergetime $TEMP_DIR/*.nc4 $FINAL_OUTPUT

echo "Successfully created final merged file: $FINAL_OUTPUT"

# 4. Clean up temporary files
echo "Cleaning up temporary files..."
rm -rf $TEMP_DIR
echo "Cleanup complete."

echo "========================================="
echo " Preprocessing Finished Successfully! "
echo "========================================="
