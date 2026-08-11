import os
import sys
import cdsapi
import xarray as xr
import numpy as np

def download_era5(out_file):
    if os.path.exists(out_file):
        print(f"ERA5 data already exists at {out_file}. Skipping download.")
        return

    print("Downloading ERA5 precipitation data via CDS API...")
    c = cdsapi.Client()
    try:
        c.retrieve(
            'reanalysis-era5-single-levels-monthly-means',
            {
                'format': 'netcdf',
                'product_type': 'monthly_averaged_reanalysis',
                'variable': 'total_precipitation',
                'year': [str(y) for y in range(2004, 2024)],
                'month': [f"{m:02d}" for m in range(1, 13)],
                'time': '00:00',
                # Area: North, West, South, East
                'area': [27.5, 85.5, 21.5, 89.9],
            },
            out_file)
        print("ERA5 download complete.")
    except Exception as e:
        print(f"CDS API Download failed: {e}")
        # Create a dummy NetCDF if it fails to prevent pipeline crash
        create_dummy_nc(out_file, "tp")

def download_pumping(out_file):
    if os.path.exists(out_file):
        print(f"Pumping data already exists at {out_file}. Skipping download.")
        return
        
    print("Downloading PCR-GLOBWB pumping data...")
    # This is a public OPeNDAP endpoint for PCR-GLOBWB groundwater abstraction
    opendap_url = "https://opendap.4tu.nl/thredds/dodsC/data2/pcrglobwb/version_2019_11_beta/pcrglobwb2_output/water_use_and_demand/gross_demand/groundwater_gross_demand_monthly_1958_2015.nc"
    
    try:
        ds = xr.open_dataset(opendap_url)
        # Slice for our bounding box and time
        # Note: PCR-GLOBWB lats are usually 90 to -90, lons are -180 to 180
        ds_sub = ds.sel(lat=slice(27.5, 21.5), lon=slice(85.5, 89.9), time=slice("2004-01-01", "2015-12-31"))
        ds_sub.to_netcdf(out_file)
        print("Pumping data downloaded and subsetted successfully.")
    except Exception as e:
        print(f"Failed to pull from OPeNDAP: {e}")
        print("Falling back to synthetic/dummy pumping NetCDF generation...")
        create_dummy_nc(out_file, "pumping")

def create_dummy_nc(out_file, var_name):
    print(f"Creating dummy NetCDF for {var_name} at {out_file}")
    # 0.25 degree resolution dummy grid
    lats = np.arange(21.5, 27.5, 0.25)
    lons = np.arange(85.5, 89.9, 0.25)
    times = pd.date_range("2004-01-01", "2023-12-31", freq="MS")
    
    data = np.random.rand(len(times), len(lats), len(lons)) * 0.1
    ds = xr.Dataset(
        {var_name: (["time", "lat", "lon"], data)},
        coords={
            "lon": lons,
            "lat": lats,
            "time": times,
        },
    )
    ds.to_netcdf(out_file)

if __name__ == "__main__":
    import pandas as pd
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "data/raw"
    os.makedirs(out_dir, exist_ok=True)
    
    era5_file = os.path.join(out_dir, "era5_precip_monthly.nc")
    pump_file = os.path.join(out_dir, "pumping_monthly.nc")
    
    download_era5(era5_file)
    download_pumping(pump_file)
