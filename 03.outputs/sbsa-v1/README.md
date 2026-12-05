# SBSA v1

SBSA v1, Spruce Beetle Susceptibility Alaska, rates each 90 m cell of forest in Alaska as susceptible or not susceptible to spruce beetle (Dendroctonus rufipennis) outbreaks. Forest is rated susceptible where its mean Sentinel-1 VV backscatter is -8.24 dB or more. The mean covers October 2014 to December 2016, before the current outbreak reached the Susitna valley.

The threshold was set on 40,922 cells of the Zwieback (2023) severity map in the Susitna valley. Of the stands the beetle later killed there, the map had rated 88% susceptible, and it rated 78% of unattacked stands not susceptible. Across 446,963 km² of forest in Alaska, 81,945 km² (18%) was rated susceptible.

## Files

| File | Contents |
|---|---|
| `sbsa_90m_v1.tif` | Two Int16 bands on the Alaska Albers grid (EPSG:3338), 29,376 by 23,500 cells of 90 m. Band 1, VV, is the mean backscatter in dB times 100, with the scale factor 0.01 written into the file. Band 2, forest, is the percent of the cell that is conifer forest. No data is -32768. |
| `sbsa_class_v1.tif` | One Byte band on the same grid. 1 no forest mapped, 2 forest not susceptible, 3 forest susceptible, 4 forest that no radar scene covered. No data is 0, outside Alaska. |
| `sbsa_class_v1.qml` | A QGIS style for `sbsa_class_v1.tif`. |
| `spruce-beetle-susceptibility-map-v1.zip` | The manuscript sources, input, scripts, and outputs, which are rebuilt using the manuscript.qmd file. |

Class 3 holds exactly the cells whose VV is -8.24 dB or more. This was checked over all 690,336,000 cells on 27 November 2026. The forest backscatter has a median of -9.62 dB, and 99.8% of forest cells lie between -15.4 and -2.2 dB. 24,864 cells, 0.03%, exceed 0 dB, which suggests strong reflectors such as buildings or steep slopes facing the satellite.

## Use

QGIS, ArcGIS Pro and rasterio read the scale factor, so VV shows in dB. A plain array read returns the stored integers, so divide VV by 100.

```r
library(terra)
sbsa <- rast("sbsa_90m_v1.tif")     # terra applies the scale factor, so VV is in dB
cls  <- rast("sbsa_class_v1.tif")
```

```python
import rasterio
with rasterio.open("sbsa_90m_v1.tif") as src:
    vv = src.read(1, masked=True) * src.scales[0]   # dB
```

The same maps are public Google Earth Engine assets, projects/srmurphy/assets/sbsa/sbsa_90m_v1 and projects/srmurphy/assets/sbsa/sbsa_class_v1. There VV and forest are stored without the file's scale factor, so divide VV by 100. A viewer with a legend and a click inspector is at https://srmurphy.projects.earthengine.app/view/spruce-beetle-susceptibility-map, and its script is users/MurphyS/sbsa:sbsa-mapping.

## Limits

Most of southeast Alaska is class 1 because the conifer layer held no data there. The map was validated in the Susitna valley, on the Kenai Peninsula and in the Matanuska-Susitna Borough. Cells are 90 m, so a stand smaller than about a hectare is not resolved. The GeoTIFFs are clipped to the state boundary. They hold 2,805 fewer valid cells than the 90 m Earth Engine asset, out of about 72.7 million.

## Version Control

The full repo with version control can be cloned from https://github.com/seamusrobertmurphy/spruce-beetle-susceptibility-map.

## Citation

Murphy, S. R. (2026). Mapping spruce beetle susceptibility across Alaska's unattacked forest stands using Sentinel-1 radar backscatter [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24750105
