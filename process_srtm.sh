#!/bin/bash

# process_srtm.sh
# This script uses GDAL to mosaic SRTM tiles, crop to the target bounding box,
# resample to the project's target resolution (0.0625 degrees), and generate slope.

set -e

TEMP_DIR="data/raw/srtm_temp"
FINAL_ELEV="data/raw/srtm_elevation.nc"
FINAL_SLOPE="data/raw/srtm_slope.nc"

# Bounding Box for Lower Ganga Basin (xmin ymin xmax ymax)
BBOX="85.0 21.0 90.5 28.0"
# Target Resolution for Downscaling (0.0625 degrees)
RES="0.0625"

echo "========================================="
echo " Starting SRTM Preprocessing with GDAL   "
echo "========================================="

if ! command -v gdalwarp &> /dev/null
then
    echo "Error: GDAL could not be found. Please install it."
    exit 1
fi

if [ ! -d "$TEMP_DIR" ] || [ -z "$(ls -A $TEMP_DIR/*.hgt 2>/dev/null)" ]; then
    echo "Error: Directory $TEMP_DIR is empty or missing .hgt files."
    echo "Please run download_srtm.py first to fetch and extract the data."
    exit 1
fi

echo "1. Building Virtual Raster (VRT) mosaic of all SRTM tiles..."
gdalbuildvrt "$TEMP_DIR/srtm_mosaic.vrt" $TEMP_DIR/*.hgt

echo "2. Cropping and Resampling Elevation to $RES degrees target resolution..."
# We resample using average/bilinear for downscaling coarse grids.
gdalwarp -t_srs EPSG:4326 -te $BBOX -tr $RES $RES -r average -of netCDF "$TEMP_DIR/srtm_mosaic.vrt" "$FINAL_ELEV" -q

echo "3. Calculating Slope (in degrees)..."
# Compute slope from the high-res mosaic first, then resample for accuracy, or just compute from the resampled grid.
# Computing from the native VRT is more accurate for slope, then we resample.
gdaldem slope -p "$TEMP_DIR/srtm_mosaic.vrt" "$TEMP_DIR/slope_highres.tif" -q
gdalwarp -t_srs EPSG:4326 -te $BBOX -tr $RES $RES -r average -of netCDF "$TEMP_DIR/slope_highres.tif" "$FINAL_SLOPE" -q

echo "Successfully created:"
echo " - Elevation: $FINAL_ELEV"
echo " - Slope:     $FINAL_SLOPE"

echo "Cleaning up temporary files..."
rm -rf "$TEMP_DIR"

echo "========================================="
echo " SRTM Preprocessing Finished!            "
echo "========================================="
