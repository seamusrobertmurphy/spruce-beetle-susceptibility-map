# Mapping spruce beetle susceptibility in Alaska’s unattacked stands using Sentinel-1 radar backscatter

Clone the repository and render the manuscript, [`01.manuscript/manuscript-2026-11-26.qmd`](01.manuscript/manuscript-2026-11-26.qmd), with the commands below. In RStudio, open that file and click Render.

```bash
git clone https://github.com/seamusrobertmurphy/spruce-beetle-susceptibility-map.git
cd spruce-beetle-susceptibility-map
quarto render 01.manuscript/manuscript-2026-11-26.qmd --to docx
```

## Contents

1. [Abstract](#abstract)
2. [Setup](#setup)
3. [Study area](#study-area)
4. [Radar correction](#radar-correction)
5. [Monthly samples](#monthly-samples)
6. [Conifer cover](#conifer-cover)
7. [Stand network](#stand-network)
8. [Cell size](#cell-size)
9. [Severity strip](#severity-strip)
10. [Height and L-band](#height-and-l-band)
11. [Forest mask](#forest-mask)
12. [Angle slope](#angle-slope)
13. [Mean backscatter](#mean-backscatter)
14. [Threshold](#threshold)
15. [Sensor diagnostics](#sensor-diagnostics)
16. [Sentinel-2 comparison](#sentinel-2-comparison)
17. [Model comparison](#model-comparison)
18. [Matanuska-Susitna survey](#matanuska-susitna-survey)
19. [Survey validation](#survey-validation)
20. [Susceptible area](#susceptible-area)
21. [Release](#release)

## Abstract

In Alaska, the spruce beetle, *Dendroctonus rufipennis* (Kirby), killed the large, dominant spruce of a stand first. The United States Forest Service rated a stand’s hazard, its susceptibility to attack, from the tree diameter, basal area and spruce proportion measured in its field inventories. In 2012, the agency mapped this hazard across Alaska at a resolution of 240 m. Remote sensing studies of spruce beetle outbreaks mostly mapped the damage from optical imagery. Few studies assessed stand susceptibility before an outbreak arrived, and no studies were found that assessed it using radar. Sentinel-1 C-band backscatter from October 2014 to December 2016, recorded largely before the outbreak, was used to map stand susceptibility across Alaska at 90 m. The map was validated against mortality data of spruce crowns killed in the Susitna valley by 2021 and against beetle attack mapped by the Forest Service’s annual aerial detection survey. Before the outbreak, the backscatter coefficient (γ0) was higher in stands the beetle later attacked than in unattacked stands, -7.72 against -9.08 dB. On inventory plots in the Matanuska-Susitna Borough, dead white spruce were taller than live white spruce, 14.6 against 10.4 m, suggesting the radar recorded stand height before attack. Of the stands the beetle later attacked in the Susitna valley, the map had rated 88% susceptible. In the Susitna valley and in all three survey regions, it ranked stands better than the Forest Service hazard map. The map rated 18% of Alaska’s 446 963 km² of forest susceptible, showing managers which stands not yet attacked to protect first.

<img src="03.outputs/figures/figure2.png" width="100%" alt="Figure 2">

**Figure 2** Study workflow of radar data (blue), training (dark blue), prediction (green), validation (dark green) and comparison data (grey), with τ the backscatter threshold.

The code below is condensed from that manuscript.

## Setup

```r
easypackages::packages(
  "bslib", "blockCV", "e1071", "exactextractr", "elevatr", "gdalcubes",
  "gdalUtilities", "geojsonsf", "geos", "ggplot2", "ggstats", "ggspatial",
  "ggmap", "ggplotify", "ggpubr", "ggrepel", "giscoR", "hdf5r", "httr",
  "httr2", "htmltools", "jsonlite", "leaflet.providers", "leafem", "libgeos",
  "luz", "lwgeom", "leaflet", "leafgl", "ncdf4", "nnet", "openxlsx",
  "parallel", "plotly", "patchwork", "randomForest", "ranger", "raster",
  "Rcpp", "RcppArmadillo", "readr", "reticulate", "RColorBrewer", "reactable",
  "rgl", "rsconnect", "RStoolbox", "rts", "rgee", "s2", "sf", "scales",
  "sits", "spdep", "stars", "stringr", "supercells", "terra", "testthat",
  "tidyverse", "tidyterra", "tools", "tmap", "tmaptools", "terrainr",
  "xgboost",
  prompt = FALSE
)

ee <- reticulate::import("ee")
ee$Initialize(project = "srmurphy")
asset_root <- "projects/srmurphy/assets"

grid_over <- function(x, res, crs) {
  b <- sf::st_bbox(x)
  terra::rast(
    xmin = floor(b[["xmin"]] / res) * res,
    xmax = ceiling(b[["xmax"]] / res) * res,
    ymin = floor(b[["ymin"]] / res) * res,
    ymax = ceiling(b[["ymax"]] / res) * res,
    resolution = res, crs = crs
  )
}

ee_tiles <- function(img, r, rows = 10, cols = ncol(r)) {
  e <- as.vector(terra::ext(r))
  s <- terra::res(r)[1]
  crs <- paste0("EPSG:", terra::crs(r, describe = TRUE)$code)
  blocks <- function(n, by) split(seq_len(n), ceiling(seq_len(n) / by))
  tiles <- expand.grid(i = blocks(nrow(r), rows), j = blocks(ncol(r), cols))
  unlist(Map(function(i, j) {
    f <- tempfile(fileext = ".tif")
    x0 <- e[1] + (min(j) - 1) * s
    y1 <- e[4] - (min(i) - 1) * s
    url <- img$getDownloadURL(list(
      crs = crs, crs_transform = c(s, 0, x0, 0, -s, y1),
      dimensions = c(length(j), length(i)),
      format = "GEO_TIFF", filePerBand = FALSE
    ))
    download.file(url, f, mode = "wb", quiet = TRUE)
    f
  }, tiles$i, tiles$j))
}

ee_download <- function(img, r, file, ...) {
  tiles <- lapply(ee_tiles(img, r, ...), terra::rast)
  terra::writeRaster(terra::merge(terra::sprc(tiles)), file)
}
```

## Study area

```r
# Zwieback et al. (2024) dead spruce crown labels
# https://doi.org/10.5281/zenodo.10569990
lab_dir <- "02.inputs/zwieback-labels"
lists <- c(training = "gpkg/list", test = "gpkg_validation/list_validation")
areas <- do.call(rbind, lapply(names(lists), function(s) {
  a <- read.csv(file.path(lab_dir, lists[[s]]), colClasses = "character")
  transform(a, set = s, dir = dirname(lists[[s]]))
}))
areas$year <- ifelse(areas$image == "014782712010_01", 2021L, 2013L)
info <- lapply(seq_len(nrow(areas)), function(i) {
  f <- file.path(lab_dir, areas$dir[i], areas$roi[i])
  list(
    extent = sf::st_read(paste0(f, "_extent.gpkg"), quiet = TRUE),
    crowns = sf::st_read(paste0(f, "_labels.gpkg"), quiet = TRUE)
  )
})
areas <- sf::st_sf(
  areas,
  crowns = sapply(info, function(a) nrow(a$crowns)),
  geometry = do.call(c, lapply(info, function(a) sf::st_geometry(a$extent)))
)
used <- areas[areas$year == 2021, ]

dead_share <- function(i) {
  a <- info[[i]]
  grid <- grid_over(a$extent, 10, "EPSG:32605")
  f <- if (nrow(a$crowns)) {
    terra::rasterize(terra::vect(a$crowns), grid, cover = TRUE)
  } else {
    terra::init(grid, 0)
  }
  f[is.na(f)] <- 0
  d <- setNames(as.data.frame(f, xy = TRUE), c("x", "y", "dead"))
  pts <- sf::st_as_sf(d, coords = c("x", "y"), crs = 32605)
  inside <- sf::st_intersects(pts, a$extent, sparse = FALSE)[, 1]
  data.frame(roi = areas$roi[i], set = areas$set[i], d[inside, ])
}
cells <- do.call(rbind, lapply(which(areas$year == 2021), dead_share))
```

```r
# USFS aerial detection survey, Alaska Region 10, damage and surveyed areas
# https://www.fs.usda.gov/foresthealth/docs/IDS_Data_for_Download/AK_Region10_AllYears.gdb.zip
gdb <- "02.inputs/ids-region10/AK_Region10_AllYears.gdb"
read_damage <- function(years, fields = "SURVEY_YEAR") {
  sf::st_read(gdb, quiet = TRUE, query = paste0(
    "SELECT ", fields, ", Shape FROM DAMAGE_AREAS_FLAT_AllYears_AK_Rgn10 ",
    "WHERE DCA_CODE = 11009 AND SURVEY_YEAR ", years
  ))
}
ads_ak <- sf::st_transform(read_damage("BETWEEN 2016 AND 2024"), 3338)

# Zwieback (2023) spruce beetle outbreak severity 2021, 90 m
# https://doi.org/10.5281/zenodo.8423568
sev_tif <- "02.inputs/zwieback-severity/merged_ref_h_c90c.tif"
sev <- terra::trim(terra::rast(sev_tif))
strip_poly <- sf::st_transform(sf::st_as_sfc(sf::st_bbox(sev)), 3338)

# US Census TIGER/Line 2018 states
# https://developers.google.com/earth-engine/datasets/catalog/TIGER_2018_States
ak_fc <- ee$FeatureCollection("TIGER/2018/States")$
  filter(ee$Filter$eq("NAME", "Alaska"))
ak <- ak_fc$geometry()
ak_box <- ee$Geometry$Rectangle(c(-170, 54, -129, 71.5), "EPSG:4326", FALSE)
alaska_geojson <- "02.inputs/context/alaska_tiger2018.geojson"
download.file(ak_fc$getDownloadURL("geojson"), alaska_geojson)
ak_sf <- sf::st_transform(sf::st_read(alaska_geojson, quiet = TRUE), 3338)

# US Census TIGER/Line 2018 counties
# https://developers.google.com/earth-engine/datasets/catalog/TIGER_2018_Counties
regions <- list(
  kenai = "02122", matsu = "02170", copper = "02261",
  interior = c("02068", "02090", "02240")
)
regions_geojson <- "02.inputs/context/regions_tiger2018.geojson"
counties <- ee$FeatureCollection("TIGER/2018/Counties")$
  filter(ee$Filter$inList("GEOID", as.list(unname(unlist(regions)))))
download.file(counties$getDownloadURL("geojson"), regions_geojson)
cty <- sf::st_transform(sf::st_read(regions_geojson, quiet = TRUE), 3338)
reg_sf <- do.call(rbind, lapply(names(regions), function(nm) {
  g <- sf::st_union(sf::st_geometry(cty[cty$GEOID %in% regions[[nm]], ]))
  sf::st_sf(region = nm, geometry = g)
}))
reg_sf <- sf::st_cast(reg_sf, "MULTIPOLYGON")
```

```r
# US Census cartographic boundary file of states, 2023
# https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_state_20m.zip
states_zip <- "02.inputs/context/cb_2023_us_state_20m.zip"
alaska <- sf::st_read(file.path("/vsizip", states_zip), quiet = TRUE)
alaska <- sf::st_transform(alaska[alaska$STUSPS == "AK", ], 3338)

# Natural Earth 1:10m rivers and US Census TIGER/Line places of Alaska
# https://www.naturalearthdata.com/downloads/10m-physical-vectors/
# https://www.census.gov/geographies/mapping-files/time-series/geo/tiger-line-file.html
ne <- "02.inputs/context/naturalearth.gpkg"
rivers <- sf::st_read(ne, "rivers", quiet = TRUE) |>
  sf::st_transform(3338) |>
  sf::st_make_valid() |>
  sf::st_intersection(sf::st_geometry(alaska))
towns <- sf::st_read(ne, "places_census", quiet = TRUE)[, "name"] |>
  sf::st_transform(3338)
towns <- towns[!duplicated(towns$name), ]

# Terrain Tiles, Mapzen elevation on AWS Open Data
# https://registry.opendata.aws/terrain-tiles/
relief <- elevatr::get_elev_raster(alaska, z = 6, clip = "locations")
hill <- function(d, z) {
  s <- terra::terrain(d * z, c("slope", "aspect"), unit = "radians")
  h <- terra::shade(s$slope, s$aspect, angle = 45, direction = 315)
  terra::crs(h) <- "EPSG:3338"
  h
}
hs <- hill(terra::rast(relief), 8)

draw <- function(xlim, ylim, places) {
  tw <- towns[towns$name %in% places, ]
  dashed <- ifelse(reg_sf$region == "copper", "dashed", "solid")
  ggplot() +
    tidyterra::geom_spatraster(data = hs) +
    scale_fill_gradient(low = "grey45", high = "white", na.value = NA) +
    geom_sf(data = alaska, fill = "#EEDFB8", alpha = 0.5, colour = "grey35") +
    geom_sf(data = rivers, colour = "#3F7FBF", linewidth = 0.25) +
    geom_sf(data = ads_ak, fill = "#C0392B", colour = "#C0392B") +
    geom_sf(data = reg_sf, fill = NA, colour = "black", linetype = dashed) +
    geom_sf(data = strip_poly, fill = NA, colour = "#1F618D", linewidth = 0.8) +
    geom_sf(data = tw, shape = 21, fill = "#2ECC40") +
    ggrepel::geom_text_repel(
      data = tw, aes(label = name, geometry = geom),
      stat = "sf_coordinates", size = 2.85, fontface = "bold", seed = 2
    ) +
    ggspatial::annotation_scale(plot_unit = "m", text_cex = 0.7) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, datum = NA) +
    theme_void() +
    theme(
      legend.position = "none",
      panel.background = element_rect(fill = "#CFE3F3"),
      panel.border = element_rect(colour = "black", fill = NA)
    )
}
inset <- function(places, pad = 40000) {
  b <- sf::st_bbox(towns[towns$name %in% places, ])
  draw(b[c(1, 3)] + c(-pad, pad), b[c(2, 4)] + c(-pad, pad), places)
}
main <- draw(
  c(-1.55e6, 1.45e6), c(4.2e5, 2.35e6),
  c("Anchorage", "Fairbanks", "Juneau", "Nome", "Bethel")
)
pan_a <- inset(
  c("Anchorage", "Kenai", "Homer", "Seward", "Palmer", "Talkeetna")
)
pan_b <- inset(c("Cantwell", "Healy", "Nenana", "Anderson", "Fairbanks"))
patchwork::wrap_plots(main, patchwork::wrap_plots(pan_a, pan_b), ncol = 1)
```

<img src="03.outputs/figures/figure1.png" width="100%" alt="Figure 1">

**Figure 1** Study area map of spruce beetle damage 2016–2024 (red), survey regions (black), Copper River basin (dashed), validation strip (blue), Cook Inlet and Susitna valley (A) and Nenana River (B).

## Radar correction

```r
# Sentinel-1 ground range detected scenes, interferometric wide swath
# https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD
s1_with <- function(band) {
  ee$ImageCollection("COPERNICUS/S1_GRD")$
    filter(ee$Filter$eq("instrumentMode", "IW"))$
    filter(ee$Filter$listContains("transmitterReceiverPolarisation", band))
}
s1 <- s1_with("VH")
s1_all <- s1_with("VV")

# Copernicus GLO-30 elevation
# https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_DEM_GLO30_2024_1
dem_tiles <- ee$ImageCollection("COPERNICUS/DEM/GLO30_2024_1")$select("DEM")
dem <- dem_tiles$mosaic()$setDefaultProjection(
  dem_tiles$filterBounds(ee$Geometry$Point(-150, 62))$first()$projection()
)

rad <- pi / 180
edge_mask <- function(img) {
  ang <- img$select("angle")
  img$updateMask(ang$gt(30.63993)$And(ang$lt(45.23993)))
}
flatten <- function(img, bands = c("VV", "VH"), smooth = FALSE) {
  m <- edge_mask(img)
  theta <- m$select("angle")$multiply(rad)
  heading <- ee$Terrain$aspect(m$select("angle"))$
    reduceRegion(ee$Reducer$mean(), m$geometry(), 1000)$get("aspect")
  phi <- ee$Image$constant(heading)$multiply(rad)
  slope <- ee$Terrain$slope(dem)$multiply(rad)
  aspect <- ee$Terrain$aspect(dem)$multiply(rad)
  alpha <- slope$tan()$multiply(phi$subtract(aspect)$cos())$atan()
  gamma0 <- ee$Image$constant(10)$pow(m$select(bands)$divide(10))$
    divide(theta$cos())
  volume <- ee$Image$constant(pi / 2)$subtract(theta)$add(alpha)$tan()$
    divide(ee$Image$constant(pi / 2)$subtract(theta)$tan())
  g <- gamma0$divide(volume)
  if (smooth) g <- g$focalMean(1.5)
  lit <- alpha$lt(theta)$And(alpha$gt(theta$subtract(pi / 2)))
  ee$Image(g$log10()$multiply(10)$updateMask(lit)$copyProperties(
    img, list("system:time_start", "relativeOrbitNumber_start")
  ))
}
to_power <- function(img) ee$Image$constant(10)$pow(ee$Image(img)$divide(10))
to_db <- function(img) img$log10()$multiply(10)
mean_lin <- function(col) col$map(to_power)$mean()
```

<img src="03.outputs/figures/figureS1.png" width="100%" alt="Figure S1">

**Figure S1.** Sentinel-1 processing chain, from orbit file to mean backscatter.

## Monthly samples

```r
months <- seq(as.Date("2017-06-01"), as.Date("2021-08-01"), by = "month")
months_pre <- seq(as.Date("2014-10-01"), as.Date("2017-05-01"), by = "month")
ym <- format(months, "%Y%m")
orbits <- c(65L, 131L)

composite <- function(col, bands, o, g, m) {
  col$filterBounds(g)$
    filter(ee$Filter$eq("relativeOrbitNumber_start", o))$
    filterDate(format(m), format(seq(m, by = "month", length.out = 2)[2]))$
    map(function(img) flatten(img, bands, smooth = TRUE))$
    median()$
    rename(paste0(bands, o, "_", format(m, "%Y%m")))
}
snap <- function(v) round((v - 5) / 10) * 10 + 5
sample_areas <- function(dir, comps) {
  for (i in seq_len(nrow(used))) {
    xy <- sf::st_coordinates(sf::st_transform(used$geometry[i], 4326))
    ring <- lapply(seq_len(nrow(xy)), function(k) c(xy[k, 1], xy[k, 2]))
    g <- ee$Geometry$Polygon(list(ring))
    f <- ee$Image$cat(comps(g))$sample(
      region = g, scale = 10, projection = "EPSG:32605",
      geometries = TRUE, dropNulls = FALSE
    )$getInfo()$features
    ll <- t(sapply(f, function(z) unlist(z$geometry$coordinates)))
    p <- sf::st_as_sf(data.frame(ll), coords = 1:2, crs = 4326) |>
      sf::st_transform(32605) |>
      sf::st_coordinates()
    vals <- dplyr::bind_rows(lapply(f, function(z) {
      c(id = 1, Filter(Negate(is.null), z$properties))
    }))[-1]
    write.csv(
      data.frame(roi = used$roi[i], x = snap(p[, 1]), y = snap(p[, 2]), vals),
      file.path(dir, paste0(used$roi[i], ".csv")),
      row.names = FALSE
    )
  }
}

samp_dir <- "02.inputs/derived/tile_samples"
pre_dir <- "02.inputs/derived/tile_samples_pre"
spec <- expand.grid(o = orbits, m = format(months), stringsAsFactors = FALSE)
sample_areas(samp_dir, function(g) {
  unname(Map(
    function(o, m) composite(s1, c("VV", "VH"), o, g, as.Date(m)),
    spec$o, spec$m
  ))
})
spec_pre <- expand.grid(
  b = c("VV", "VH"), o = orbits, m = format(months_pre),
  stringsAsFactors = FALSE
)
sample_areas(pre_dir, function(g) {
  unname(Map(
    function(b, o, m) {
      composite(if (b == "VV") s1_all else s1, b, o, g, as.Date(m))
    },
    spec_pre$b, spec_pre$o, spec_pre$m
  ))
})
```

<img src="03.outputs/figures/fig-zwieback-data.png" width="100%" alt="Label areas">

**Label areas** Crown label areas (black), severity map (yellow) and aerial survey damage (red), at 1:1,000,000.

```r
read_dir <- function(dir) {
  files <- list.files(dir, "\\.csv$", full.names = TRUE)
  dplyr::bind_rows(lapply(files, read.csv, colClasses = c(roi = "character")))
}
bands <- paste0(c("VV", "VH"), rep(orbits, each = 2))
samples <- merge(cells, read_dir(samp_dir), by = c("roi", "x", "y"))
cube <- array(
  NA_real_, c(nrow(samples), length(ym), length(bands)),
  list(NULL, ym, bands)
)
for (b in bands) {
  has <- intersect(paste0(b, "_", ym), names(samples))
  cube[, sub(".*_", "", has), b] <- as.matrix(samples[, has])
}
samples <- samples[, c("roi", "set", "x", "y", "dead")]

fill <- function(v) {
  if (sum(!is.na(v)) < 2) {
    return(v)
  }
  approx(seq_along(v), v, seq_along(v), rule = 2)$y
}
cube <- aperm(apply(cube, c(1, 3), fill), c(2, 1, 3))

ctr <- aggregate(cbind(x, y) ~ roi, samples[samples$set == "training", ], mean)
ctr <- sf::st_as_sf(ctr, coords = c("x", "y"), crs = 32605)
folds <- blockCV::cv_spatial(
  ctr,
  k = 5, size = 15000, selection = "random", seed = 20260915,
  progress = FALSE, report = FALSE, plot = FALSE
)
samples$fold <- folds$folds_ids[match(samples$roi, ctr$roi)]
```

## Conifer cover

```r
# ABoVE conifer top cover of 2015 and 2020 (Macander and Nelson 2022)
# https://doi.org/10.3334/ORNLDAAC/2032
daac <- paste0(
  "https://data.ornldaac.earthdata.nasa.gov/protected/above/",
  "AK_Yukon_PFT_TopCover/data/"
)
con_file <- function(y) {
  sprintf("02.inputs/covariates/conifer_topcover_%d_alaska.tif", y)
}
for (y in c(2015L, 2020L)) {
  raw <- sprintf("ABoVE_PFT_Top_Cover_ConiferTree_%d.tif", y)
  jar <- tempfile()
  download.file(
    paste0(daac, raw), raw,
    method = "curl", mode = "wb",
    extra = paste("--netrc -L -c", jar, "-b", jar)
  )
  r <- terra::rast(raw)
  terra::crop(
    r, terra::project(terra::vect(ak_sf), terra::crs(r)),
    mask = TRUE, filename = con_file(y), datatype = "INT1U", NAflag = 255,
    gdal = c("COMPRESS=DEFLATE", "TILED=YES")
  )
}
conifer <- terra::rast(con_file(2020L))
conifer_on <- function(r) {
  box <- terra::as.polygons(terra::ext(r), crs = terra::crs(r))
  terra::crop(conifer, terra::project(box, terra::crs(conifer))) |>
    terra::project(r, method = "average")
}
label_of <- function(dead, cover) {
  ifelse(dead >= 0.01, "dead", ifelse(dead == 0 & cover >= 5, "alive", NA))
}

# con_file(2015L), uploaded in the Code Editor with 255 as no data
con_asset <- file.path(asset_root, "sbsa/conifer_topcover_2015_alaska")
```

## Stand network

```r
org <- aggregate(cbind(x0 = x, y0 = y) ~ roi, samples, min)
o <- org[match(samples$roi, org$roi), ]
samples$stand <- paste(
  samples$roi, (samples$x - o$x0) %/% 90, (samples$y - o$y0) %/% 90
)
g <- samples$stand %in% names(which(table(samples$stand) == 81))
stands <- aggregate(cbind(x, y, dead) ~ stand + roi + set, samples[g, ], mean)
stands$fold <- samples$fold[match(stands$roi, samples$roi)]
pts <- sf::st_as_sf(stands, coords = c("x", "y"), crs = 32605)
ll <- sf::st_coordinates(sf::st_transform(pts, 4326))
stands$lon <- ll[, 1]
stands$lat <- ll[, 2]
sq <- sf::st_buffer(pts, 45, endCapStyle = "SQUARE") |>
  sf::st_transform(terra::crs(conifer)) |>
  terra::vect()
stands$conifer <- terra::extract(
  terra::crop(conifer, terra::ext(sq) + 100), sq,
  fun = mean, na.rm = TRUE, ID = FALSE
)[, 1]
stands$label <- label_of(stands$dead, stands$conifer)

pre <- read_dir(pre_dir)
key <- function(d) paste(d$roi, d$x, d$y)
pre <- pre[match(key(samples), key(pre)), ]
ym_all <- format(
  seq(as.Date("2014-10-01"), as.Date("2021-08-01"), by = "month"), "%Y%m"
)
monthly <- function(b, rows) {
  P <- pre[rows, grep(paste0("^", b, "_"), names(pre)), drop = FALSE]
  names(P) <- sub(".*_", "", names(P))
  as.matrix(cbind(P, setNames(as.data.frame(cube[rows, , b]), ym)))
}
lin_mean <- function(M, id, ...) {
  power <- rowsum(10^(M / 10), id, na.rm = TRUE, ...)
  10 * log10(power / rowsum((!is.na(M)) + 0, id, ...))
}
scube <- array(
  NA_real_, c(nrow(stands), length(ym_all), length(bands)),
  list(stands$stand, ym_all, bands)
)
for (b in bands) {
  M <- lin_mean(monthly(b, g), samples$stand[g])
  scube[, colnames(M), b] <- M[stands$stand, ]
}
scube <- aperm(apply(scube, c(1, 3), fill), c(2, 1, 3))
```

```r
designs <- list(
  VV_2014 = list(bands = c("VV65", "VV131"), from = "201410"),
  all_2017 = list(bands = bands, from = "201706")
)
steps <- function(d) match(d$from, ym_all):length(ym_all)
ok_st <- function(d) {
  rowSums(is.na(scube[, steps(d), d$bands, drop = FALSE])) == 0
}
as_sits_st <- function(rows, d) {
  j <- steps(d)
  dates <- as.Date(paste0(ym_all[j], "01"), "%Y%m%d")
  tb <- tibble::tibble(
    longitude = stands$lon[rows], latitude = stands$lat[rows],
    start_date = dates[1], end_date = tail(dates, 1),
    label = dplyr::coalesce(stands$label[rows], "alive"), cube = "S1",
    time_series = lapply(rows, function(i) {
      tibble::as_tibble(cbind(data.frame(Index = dates), scube[i, j, d$bands]))
    })
  )
  class(tb) <- c("sits", class(tb))
  tb
}
fit_st <- function(rows, d) {
  set.seed(20260915)
  sits::sits_train(as_sits_st(rows, d), sits::sits_tempcnn(
    epochs = 60L, patience = 10L, seed = 20260915L, verbose = FALSE
  ))
}
p_dead_st <- function(m, rows, d) {
  out <- sits::sits_classify(
    as_sits_st(rows, d), m,
    multicores = 1L, progress = FALSE
  )
  sapply(out$predicted, function(z) z$dead)
}
predicted <- function(m, rows, d, nm, ...) {
  cols <- c("stand", "roi", "set", "fold", "dead", "conifer")
  p <- p_dead_st(m, rows, d)
  data.frame(stands[rows, cols], design = nm, ..., p_dead = p)
}

torch::torch_manual_seed(20260915)
tr <- stands$set == "training"
blind <- list()
models <- list()
for (nm in names(designs)) {
  d <- designs[[nm]]
  ok <- ok_st(d)
  lab <- ok & !is.na(stands$label)
  for (f in 1:5) {
    m <- fit_st(which(lab & tr & stands$fold != f), d)
    models[[paste(nm, f)]] <- m
    held <- which(ok & tr & stands$fold == f)
    blind[[paste(nm, f)]] <- predicted(m, held, d, nm)
  }
  m <- fit_st(which(lab & tr), d)
  blind[[paste(nm, "test")]] <- predicted(m, which(ok & !tr), d, nm)
}
fitted <- lapply(names(models), function(k) {
  nm <- sub(" \\d$", "", k)
  f <- as.integer(sub("^.* ", "", k))
  d <- designs[[nm]]
  rows <- which(ok_st(d) & !is.na(stands$label) & tr & stands$fold != f)
  predicted(models[[k]], rows, d, nm, fold_model = f)
})
spred_csv <- "03.outputs/stand_predictions.csv"
strain_csv <- "03.outputs/stand_predictions_train.csv"
write.csv(do.call(rbind, blind), spred_csv, row.names = FALSE)
write.csv(do.call(rbind, fitted), strain_csv, row.names = FALSE)
```

```r
auc <- function(x, y) {
  r <- rank(x)
  n1 <- sum(y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * (length(y) - n1))
}
sp <- read.csv(spred_csv, colClasses = c(roi = "character"))
sp$hit <- sp$p_dead >= 0.5
sp$label <- label_of(sp$dead, sp$conifer) == "dead"
score_st <- function(d) {
  d <- d[!is.na(d$label), ]
  tp <- sum(d$hit & d$label)
  data.frame(
    design = d$design[1], set = d$set[1],
    dead = sum(d$label), alive = sum(!d$label),
    precision = tp / sum(d$hit), recall = tp / sum(d$label),
    F1 = 2 * tp / (sum(d$hit) + sum(d$label)),
    AUC = auc(d$p_dead, d$label)
  )
}
sacc <- do.call(rbind, lapply(split(sp, list(sp$design, sp$set)), score_st))
write.csv(sacc, "03.outputs/stand_accuracy.csv", row.names = FALSE)

era <- function(a, b) which(ym_all >= a & ym_all <= b)
lab_st <- !is.na(stands$label) & tr
dead_st <- stands$label[lab_st] == "dead"
change <- do.call(rbind, lapply(c("VH65", "VV131", "VV65"), function(b) {
  before <- rowMeans(scube[lab_st, era("201410", "201612"), b])
  after <- rowMeans(scube[lab_st, era("201906", "202108"), b])
  delta <- after - before
  tt <- t.test(delta[dead_st], delta[!dead_st])
  data.frame(
    band = b,
    auc_pre = auc(before, dead_st), auc_late = auc(after, dead_st),
    auc_change = auc(delta, dead_st),
    auc_conifer = auc(stands$conifer[lab_st], dead_st),
    change_dead = mean(delta[dead_st]), change_alive = mean(delta[!dead_st]),
    pre_dead = mean(before[dead_st]), pre_alive = mean(before[!dead_st]),
    t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value
  )
}))
write.csv(change, "03.outputs/stand_change.csv", row.names = FALSE)
```

## Cell size

```r
bands3 <- c("VV65", "VV131", "VH65")
rows <- which(g & samples$set == "training")
o <- org[match(samples$roi[rows], org$roi), ]
ids <- list(
  `10` = as.character(rows),
  `30` = paste(
    samples$roi[rows],
    (samples$x[rows] - o$x0) %/% 30, (samples$y[rows] - o$y0) %/% 30
  ),
  `90` = samples$stand[rows]
)
xy <- sf::st_as_sf(samples[rows, ], coords = c("x", "y"), crs = 32605) |>
  sf::st_transform(terra::crs(conifer))
con10 <- terra::extract(conifer, terra::vect(xy), ID = FALSE)[, 1]

level <- function(b, id) {
  L <- lin_mean(monthly(b, rows), id, reorder = FALSE)
  full <- matrix(
    NA_real_, nrow(L), length(ym_all),
    dimnames = list(rownames(L), ym_all)
  )
  full[, colnames(L)] <- L
  rowMeans(t(apply(full, 1, fill))[, era("201410", "201612"), drop = FALSE])
}
at_size <- function(k) {
  id <- ids[[k]]
  s <- rowsum(cbind(dead = samples$dead[rows], n = 1), id, reorder = FALSE)
  cover <- rowsum(
    cbind(sum = ifelse(is.na(con10), 0, con10), n = !is.na(con10)), id,
    reorder = FALSE
  )
  d <- data.frame(
    roi = samples$roi[rows][match(rownames(s), id)],
    label = label_of(s[, "dead"] / s[, "n"], cover[, "sum"] / cover[, "n"]),
    sapply(bands3, level, id = id)[rownames(s), , drop = FALSE]
  )
  d[!is.na(d$label), ]
}
cs <- sapply(names(ids), at_size, simplify = FALSE)
auc_of <- function(d, i, b) {
  x <- d[[b]][i]
  ok <- !is.na(x)
  auc(x[ok], d$label[i][ok] == "dead")
}
est <- sapply(cs, function(d) {
  sapply(bands3, function(b) auc_of(d, seq_len(nrow(d)), b))
})

set.seed(20261115)
rois <- sort(unique(samples$roi[rows]))
idx <- lapply(cs, function(d) split(seq_len(nrow(d)), d$roi))
boot <- replicate(1000L, {
  r <- sample(rois, replace = TRUE)
  sapply(names(cs), function(k) {
    i <- unlist(idx[[k]][r], use.names = FALSE)
    sapply(bands3, function(b) auc_of(cs[[k]], i, b))
  })
})
ci <- apply(boot, 1:2, quantile, c(0.025, 0.975), na.rm = TRUE)
stand_scale <- data.frame(
  band = bands3, cell_m = rep(names(cs), each = 3),
  auc = c(est), lo = c(ci[1, , ]), hi = c(ci[2, , ])
)
```

```r
stand_scale$cell_m <- factor(stand_scale$cell_m, c("10", "30", "90"))
nudge <- position_dodge(0.25)
ggplot(stand_scale, aes(cell_m, auc, colour = band, group = band)) +
  geom_line(position = nudge) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = nudge) +
  scale_colour_manual(
    values = c(VV65 = "#1F618D", VV131 = "#C0392B", VH65 = "grey40")
  ) +
  labs(x = "Cell size (m)", y = "AUC", colour = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(
  "03.outputs/figures/readme-cell-size.png",
  width = 6.3, height = 3.2, dpi = 300
)
```

<img src="03.outputs/figures/readme-cell-size.png" width="100%" alt="Cell size">

**Cell size** Area under the curve (AUC) of mean backscatter at 10, 30 and 90 m cells on the crown labels, with 95% bootstrap intervals. VV65 and VH65, ascending orbit 65; VV131, descending orbit 131.

## Severity strip

```r
eras <- list(
  pre = c("2014-10-01", "2017-01-01"), late = c("2019-06-01", "2021-09-01")
)
orbit_mean <- function(o, dates, name) {
  scenes <- s1_all$
    filter(ee$Filter$eq("relativeOrbitNumber_start", o))$
    filterDate(dates[1], dates[2])$
    map(function(img) flatten(img, "VV"))
  to_db(mean_lin(scenes))$rename(name)
}
levels_img <- ee$Image$cat(list(
  orbit_mean(65L, eras$pre, "VV65_pre"),
  orbit_mean(131L, eras$pre, "VV131_pre"),
  orbit_mean(65L, eras$late, "VV65_late"),
  orbit_mean(131L, eras$late, "VV131_late")
))
land_tif <- "02.inputs/derived/landscape_s1_levels.tif"
ee_download(levels_img, sev, land_tif)
lv <- terra::rast(land_tif)
names(lv) <- c("VV65_pre", "VV131_pre", "VV65_late", "VV131_late")

surv <- sf::st_transform(read_damage("BETWEEN 2017 AND 2024"), 32605)
in_surv <- terra::rasterize(terra::vect(surv), lv, field = 1, background = 0)
land <- na.omit(data.frame(
  sev = terra::values(terra::resample(sev, lv, method = "near"))[, 1],
  terra::values(lv),
  conifer = terra::values(conifer_on(lv))[, 1],
  survey = terra::values(in_surv)[, 1]
))
land$class <- label_of(land$sev, land$conifer)
lab_l <- !is.na(land$class)
dead_l <- land$class == "dead"
forest_l <- land$conifer >= 5
```

## Height and L-band

```r
# USGS 3DEP 10 m terrain
# https://developers.google.com/earth-engine/datasets/catalog/USGS_3DEP_10m_collection
dtm <- ee$ImageCollection("USGS/3DEP/10m_collection")$mosaic()$
  select("elevation")$rename("dtm")
glo <- dem_tiles$mosaic()$rename("glo")
# ArcticDEM version 4 surface model
# https://developers.google.com/earth-engine/datasets/catalog/UMN_PGC_ArcticDEM_V4_2m_mosaic
arctic <- ee$Image("UMN/PGC/ArcticDEM/V4/2m_mosaic")$
  select("elevation")$rename("arctic")
# ALOS PALSAR and PALSAR-2 yearly L-band mosaics
# https://developers.google.com/earth-engine/datasets/catalog/JAXA_ALOS_PALSAR_YEARLY_SAR
lband <- function(y1, y2, name) {
  gamma0 <- function(img) {
    img$select(c("HH", "HV"))$pow(2)$multiply(10^-8.3)$
      updateMask(img$select("qa")$eq(255))
  }
  ee$ImageCollection("JAXA/ALOS/PALSAR/YEARLY/SAR")$
    filterDate(paste0(y1, "-01-01"), paste0(y2, "-12-31"))$
    map(gamma0)$mean()$rename(paste0(c("HH", "HV"), "_", name))
}
at <- function(img, m, crs = "EPSG:32605", max = 1024L) {
  img$setDefaultProjection(crs, NULL, m)$
    reduceResolution(ee$Reducer$mean(), maxPixels = max)
}

structure_img <- ee$Image$cat(list(
  at(dtm, 10), at(glo, 30), at(arctic, 10),
  at(lband(2015, 2016, "pre"), 25), at(lband(2019, 2020, "late"), 25)
))
struct_tif <- "02.inputs/derived/landscape_structure.tif"
ee_download(structure_img, sev, struct_tif, rows = 60)
st <- terra::rast(struct_tif)
names(st) <- c("dtm", "glo", "arctic", "HH_pre", "HV_pre", "HH_late", "HV_late")

sv <- as.data.frame(terra::values(st))[as.integer(rownames(land)), ]
sv$arctic[!is.na(sv$arctic) & sv$arctic <= 0] <- NA
land <- cbind(
  land,
  height_glo = sv$glo - sv$dtm, height_arctic = sv$arctic - sv$dtm,
  HV_pre = 10 * log10(sv$HV_pre), HH_pre = 10 * log10(sv$HH_pre),
  HV_change = 10 * log10(sv$HV_late / sv$HV_pre)
)

auc_ok <- function(x, y) {
  ok <- !is.na(x)
  auc(x[ok], y[ok])
}
rho <- function(x, y) cor(x, y, method = "spearman", use = "complete.obs")
sources <- c(
  "height_glo", "height_arctic", "HV_pre", "HH_pre", "HV_change",
  "VV65_pre", "VV131_pre"
)
struct <- sapply(sources, function(v) {
  x <- land[[v]]
  ok <- !is.na(x)
  c(
    n = sum(ok & lab_l), AUC = auc_ok(x[lab_l], dead_l[lab_l]),
    dead = mean(x[ok & lab_l & dead_l]), alive = mean(x[ok & lab_l & !dead_l]),
    rho_sev = rho(x[forest_l], land$sev[forest_l]),
    rho_VV65 = rho(x[forest_l], land$VV65_pre[forest_l]),
    rho_VV131 = rho(x[forest_l], land$VV131_pre[forest_l])
  )
})
write.csv(struct, "03.outputs/landscape_structure.csv")
```

## Forest mask

```r
# LANDFIRE existing vegetation type 1.4.0, Alaska
# https://developers.google.com/earth-engine/datasets/catalog/LANDFIRE_Vegetation_EVT_v1_4_0
landfire <- ee$ImageCollection("LANDFIRE/Vegetation/EVT/v1_4_0")$
  filter(ee$Filter$eq("system:index", "AK"))$first()$select("EVT")
host_codes <- c(
  3600L, 3601L, 3603L, 3677L, 3679L, 3644L, 3654L, 3602L, 3606L, 3646L,
  3648L, 3650L, 3678L, 3780L, 3789L
)
spruce <- landfire$remap(
  as.list(host_codes), as.list(rep(1L, length(host_codes))), 0L
)
forest30 <- ee$Image(con_asset)$gte(5)
west <- ee$Image$pixelLonLat()$select("longitude")$lt(-141)
forest_map30 <- forest30$unmask(spruce$updateMask(west), FALSE)
```

## Angle slope

```r
s1_pre <- s1_all$filterBounds(ak)$filterDate(eras$pre[1], eras$pre[2])
fit_scene <- function(img) {
  img <- ee$Image(img)
  fit <- flatten(img, "VV")$rename("VV")$addBands(img$select("angle"))$
    updateMask(forest30)$select(list("angle", "VV"))$
    reduceRegion(
    ee$Reducer$linearFit(), img$geometry(), 300,
    maxPixels = 1e9, tileScale = 4
  )
  ee$Feature(NULL, fit)$set(list(
    orbit = img$get("relativeOrbitNumber_start"),
    date = img$date()$format("YYYY-MM-dd")
  ))
}
scenes <- s1_pre$randomColumn("r", 20261014L)$sort("r")$limit(150L)
fits <- dplyr::bind_rows(lapply(
  scenes$map(fit_scene)$getInfo()$features,
  function(f) Filter(Negate(is.null), f$properties)
))
angle_slope <- median(fits$scale, na.rm = TRUE)
write.csv(
  data.frame(fits, slope_median = angle_slope),
  "03.outputs/statewide_angle.csv",
  row.names = FALSE
)
```

The median slope was -0.0031 dB per degree, from 92 of the 150 scenes ([`statewide_angle.csv`](03.outputs/statewide_angle.csv)).

```r
ggplot(fits[!is.na(fits$scale), ], aes(scale)) +
  geom_histogram(bins = 30, fill = "grey40") +
  geom_vline(xintercept = angle_slope, linetype = "dashed") +
  labs(x = "Slope (dB per degree)", y = "Scenes") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank())
ggsave(
  "03.outputs/figures/readme-angle-slope.png",
  width = 6.3, height = 3.2, dpi = 300
)
```

<img src="03.outputs/figures/readme-angle-slope.png" width="100%" alt="Angle slopes">

**Angle slopes** Slope of VV backscatter on incidence angle in the 92 fitted scenes, with the median (dashed). dB, decibels.

## Mean backscatter

```r
norm_vv <- function(img) {
  flatten(img, "VV")$rename("VV")$
    subtract(img$select("angle")$subtract(38)$multiply(angle_slope))$
    rename("VV")
}
stats <- s1_pre$map(norm_vv)$
  map(function(img) to_power(img)$rename("VV"))$
  reduce(ee$Reducer$mean()$combine(ee$Reducer$count(), sharedInputs = TRUE))
pooled_s1 <- ee$Image$cat(list(
  to_db(stats$select("VV_mean"))$rename("VV"),
  stats$select("VV_count")$rename("scenes")
))
pooled_image <- function(crs = "EPSG:3338") {
  forest <- at(forest_map30$unmask(0)$rename("forest"), 10, crs, 256L)
  ee$Image$cat(list(pooled_s1, forest))$updateMask(forest$gt(0))
}
pooled <- pooled_image()

asset_id <- file.path(asset_root, "spruce_susceptibility_alaska_90m_v4")
ee$batch$Export$image$toAsset(
  image = pooled$multiply(100)$round()$toInt16(),
  description = basename(asset_id), assetId = asset_id,
  region = ak_box, crs = "EPSG:3338",
  crsTransform = list(90, 0, 0, 0, -90, 0), maxPixels = 1e10,
  pyramidingPolicy = list(.default = "mean"), shardSize = 64L
)$start()
```

Public asset, `projects/srmurphy/assets/sbsa/sbsa_90m_v1`.

## Threshold

```r
pooled_tif <- "02.inputs/derived/landscape_s1_pooled.tif"
ee_download(pooled_image("EPSG:32605"), sev, pooled_tif)
pl <- terra::rast(pooled_tif)
names(pl) <- c("VV_pooled", "scenes", "forest")
pl$VV_pooled <- terra::ifel(pl$forest == 0 | pl$scenes == 0, NA, pl$VV_pooled)
pv <- as.data.frame(terra::values(pl))[as.integer(rownames(land)), ]
land$VV_pooled <- pv$VV_pooled
land$scenes <- pv$scenes

youden <- function(x, y) {
  ok <- !is.na(x)
  x <- x[ok]
  y <- y[ok]
  th <- sort(unique(round(x, 2)))
  j <- sapply(th, function(t) mean(x[y] >= t) + mean(x[!y] < t) - 1)
  th[which.max(j)]
}
vv <- land$VV_pooled
dead <- lab_l & dead_l
alive <- lab_l & !dead_l
thr <- youden(vv[lab_l], dead_l[lab_l])
pooled_strip <- c(
  n = sum(lab_l & !is.na(vv)),
  AUC = auc_ok(vv[lab_l], dead_l[lab_l]),
  AUC_survey = auc_ok(vv[forest_l], land$survey[forest_l] == 1),
  dead = mean(vv[dead], na.rm = TRUE),
  alive = mean(vv[alive], na.rm = TRUE),
  scenes = median(land$scenes[forest_l], na.rm = TRUE),
  rho_glo = rho(vv[forest_l], land$height_glo[forest_l]),
  rho_arctic = rho(vv[forest_l], land$height_arctic[forest_l]),
  thr_VV = thr,
  sens_VV = mean(vv[dead] >= thr, na.rm = TRUE),
  spec_VV = mean(vv[alive] < thr, na.rm = TRUE),
  n_dead = sum(dead & !is.na(vv)),
  n_alive = sum(alive & !is.na(vv)),
  acc_VV = mean((vv[lab_l] >= thr) == dead_l[lab_l], na.rm = TRUE)
)
write.csv(
  data.frame(t(pooled_strip)), "03.outputs/statewide_strip.csv",
  row.names = FALSE
)
```

On 40 922 labelled cells, the threshold was -8.24 dB and the area under the curve was 0.87 ([`statewide_strip.csv`](03.outputs/statewide_strip.csv)).

```r
strip_cells <- na.omit(data.frame(
  VV = vv[lab_l],
  class = ifelse(dead_l[lab_l], "Attacked", "Unattacked")
))
ggplot(strip_cells, aes(VV, fill = class)) +
  geom_density(alpha = 0.6, colour = NA) +
  geom_vline(xintercept = thr, linetype = "dashed") +
  scale_fill_manual(values = c(Attacked = "#C0392B", Unattacked = "#1F618D")) +
  labs(x = "Mean VV backscatter (dB)", y = "Density", fill = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(
  "03.outputs/figures/readme-backscatter.png",
  width = 6.3, height = 3.2, dpi = 300
)
```

<img src="03.outputs/figures/readme-backscatter.png" width="100%" alt="Backscatter by class">

**Backscatter by class** Mean VV backscatter of attacked and unattacked cells of the severity map, with the -8.24 dB threshold (dashed). dB, decibels.

```r
roc <- pROC::roc(
  as.integer(dead_l[lab_l]), vv[lab_l],
  direction = "<", quiet = TRUE
)
curve <- data.frame(x = 1 - roc$specificities, y = roc$sensitivities)
chosen <- data.frame(
  x = 1 - pooled_strip[["spec_VV"]], y = pooled_strip[["sens_VV"]]
)
ggplot(curve, aes(x, y)) +
  geom_abline(linetype = "dotted") +
  geom_path() +
  geom_point(data = chosen, colour = "#C0392B", size = 2) +
  coord_equal() +
  labs(x = "1 - specificity", y = "Sensitivity") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank())
ggsave(
  "03.outputs/figures/readme-roc.png",
  width = 3.6, height = 3.6, dpi = 300
)
```

<img src="03.outputs/figures/readme-roc.png" width="60%" alt="Accuracy curve">

**Accuracy curve** Receiver operating characteristic curve of mean VV backscatter on the severity map, with the -8.24 dB threshold (red). AUC = 0.87. AUC, area under the curve.

## Sensor diagnostics

```r
M_index <- function(x, y) {
  abs(mean(x[y]) - mean(x[!y])) / (sd(x[y]) + sd(x[!y]))
}
confusion <- function(hit, y) {
  tp <- sum(hit & y)
  fp <- sum(hit & !y)
  fn <- sum(!hit & y)
  tn <- sum(!hit & !y)
  n <- length(y)
  po <- (tp + tn) / n
  pe <- ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n^2
  ci <- binom.test(tp + tn, n)$conf.int
  c(
    kappa = (po - pe) / (1 - pe),
    com_dead = fp / (tp + fp), com_living = fn / (fn + tn),
    om_dead = fn / (tp + fn), om_living = fp / (fp + tn),
    OA = po, OA_lo = ci[1], OA_hi = ci[2]
  )
}
score_source <- function(x, y, thr = NULL, M = TRUE) {
  ok <- !is.na(x)
  x <- x[ok]
  y <- y[ok]
  if (is.null(thr)) thr <- youden(x, y)
  roc <- pROC::roc(as.integer(y), x, quiet = TRUE, direction = "<")
  ci <- as.numeric(pROC::ci.auc(roc, method = "delong"))
  c(
    dead = sum(y), living = sum(!y),
    M = if (M) M_index(x, y) else NA,
    p_M = if (M) wilcox.test(x[y], x[!y])$p.value else NA,
    AUC = ci[2], AUC_lo = ci[1], AUC_hi = ci[3], thr = thr,
    confusion(x >= thr, y)
  )
}

strip_sources <- c(
  VV_pooled = "Sentinel-1 VV, statewide product",
  VV65_pre = "Sentinel-1 VV, ascending orbit 65",
  VV131_pre = "Sentinel-1 VV, descending orbit 131",
  height_glo = "GLO-30 surface minus terrain",
  height_arctic = "ArcticDEM surface minus terrain",
  HV_pre = "PALSAR L-band HV", HH_pre = "PALSAR L-band HH"
)
network <- "Temp network, blind crown folds"
spt <- read.csv(strain_csv, colClasses = c(roi = "character"))
spt$label <- label_of(spt$dead, spt$conifer) == "dead"
net_te <- sp[sp$design == "VV_2014" & sp$set == "training" & !is.na(sp$label), ]
net_te <- net_te[order(net_te$stand), ]
net_tr <- spt[spt$design == "VV_2014" & !is.na(spt$label), ]

sep <- rbind(
  t(sapply(names(strip_sources), function(v) {
    score_source(land[[v]][lab_l], dead_l[lab_l])
  })),
  network = score_source(net_te$p_dead, net_te$label, thr = 0.5, M = FALSE)
)
write.csv(
  data.frame(
    source = c(strip_sources, network),
    label = rep(c("Severity map", "Crown labels"), c(7, 1)),
    sep, row.names = NULL
  ),
  "03.outputs/diagnostics_separability.csv",
  row.names = FALSE
)

knn_weights <- function(xy) {
  spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(xy, k = 8)))
}
predictors <- c(
  "VV_pooled", "VV65_pre", "VV131_pre", "height_glo", "HV_pre", "HH_pre"
)
dd <- na.omit(data.frame(
  cell = as.integer(rownames(land))[lab_l], y = dead_l[lab_l],
  land[lab_l, predictors]
))
xy <- terra::xyFromCell(lv, dd$cell)
lw <- knn_weights(xy)
set.seed(20261018)
ac <- blockCV::cv_spatial_autocor(
  r = c(
    pl$VV_pooled, lv$VV65_pre, lv$VV131_pre, st$glo - st$dtm,
    10 * log10(st$HV_pre)
  ),
  num_sample = 5000L, plot = FALSE, progress = FALSE
)
blk <- min(max(ac$range, 1000), 15000)
fd <- blockCV::cv_spatial(
  x = sf::st_as_sf(data.frame(xy), coords = c("x", "y"), crs = 32605),
  k = 5L, size = blk, selection = "random", seed = 20261018,
  progress = FALSE, report = FALSE, plot = FALSE
)$folds_ids

rmse <- function(y, p) sqrt(mean((y - p)^2))
u_bias <- function(y, p) (mean(p) - mean(y))^2 / mean((p - y)^2)
fit_diag <- function(f, data, folds) {
  m <- glm(f, family = binomial, data = data)
  p <- fitted(m)
  y <- data$y
  e <- y - p
  n <- nrow(data)
  dev <- m$null.deviance - m$deviance
  r2 <- (1 - exp(-dev / n)) / (1 - exp(-m$null.deviance / n))
  grp <- cut(
    p, unique(quantile(p, seq(0, 1, length.out = 11))),
    include.lowest = TRUE
  )
  o <- tapply(y, grp, sum)
  ex <- tapply(p, grp, sum)
  hl <- sum((o - ex)^2 / (ex * (1 - ex / tapply(p, grp, length))))
  mi <- spdep::moran.test(e, lw, randomisation = TRUE)
  cv <- lapply(sort(unique(folds)), function(k) {
    mk <- glm(f, family = binomial, data = data[folds != k, ])
    pk <- predict(mk, data[folds == k, ], type = "response")
    list(
      train = rmse(data$y[folds != k], fitted(mk)),
      test = rmse(data$y[folds == k], pk), p = pk, y = data$y[folds == k]
    )
  })
  tr <- mean(sapply(cv, `[[`, "train"))
  te <- mean(sapply(cv, `[[`, "test"))
  c(
    R2 = r2,
    p_R2 = pchisq(dev, m$df.null - m$df.residual, lower.tail = FALSE),
    HL = hl, p_HL = pchisq(hl, nlevels(grp) - 2, lower.tail = FALSE),
    Brier = mean(e^2), RMSE = rmse(y, p), rRMSE = 100 * rmse(y, p) / mean(y),
    MAE = mean(abs(e)), RMSE_train = tr, RMSE_test = te, ratio = te / tr,
    U_bias = u_bias(
      unlist(lapply(cv, `[[`, "y")), unlist(lapply(cv, `[[`, "p"))
    ),
    I = unname(mi$estimate[1]), p_I = mi$p.value,
    DW = sum(diff(e)^2) / sum(e^2)
  )
}
fit_forms <- list(
  "Sentinel-1 VV, statewide product" = y ~ VV_pooled,
  "Sentinel-1 VV, ascending orbit 65" = y ~ VV65_pre,
  "Sentinel-1 VV, descending orbit 131" = y ~ VV131_pre,
  "GLO-30 surface minus terrain" = y ~ height_glo,
  "PALSAR L-band HV" = y ~ HV_pre,
  "Two C-band orbits" = y ~ VV65_pre + VV131_pre,
  "L-band HV and HH" = y ~ HV_pre + HH_pre,
  "C-band and height" = y ~ VV65_pre + VV131_pre + height_glo,
  "L-band and height" = y ~ HV_pre + HH_pre + height_glo,
  "All five sources" = y ~ VV65_pre + VV131_pre + HV_pre + HH_pre + height_glo
)

net_fold <- sapply(1:5, function(f) {
  a <- net_tr[net_tr$fold_model == f, ]
  b <- net_te[net_te$fold == f, ]
  c(train = rmse(a$label, a$p_dead), test = rmse(b$label, b$p_dead))
})
e_net <- net_te$label - net_te$p_dead
at_stand <- match(net_te$stand, stands$stand)
mi_net <- spdep::moran.test(
  e_net, knn_weights(as.matrix(stands[at_stand, c("x", "y")])),
  randomisation = TRUE
)
net_fit <- c(
  R2 = NA, p_R2 = NA, HL = NA, p_HL = NA,
  Brier = mean(e_net^2), RMSE = sqrt(mean(e_net^2)),
  rRMSE = 100 * sqrt(mean(e_net^2)) / mean(net_te$label),
  MAE = mean(abs(e_net)),
  RMSE_train = mean(net_fold["train", ]),
  RMSE_test = mean(net_fold["test", ]),
  ratio = mean(net_fold["test", ]) / mean(net_fold["train", ]),
  U_bias = u_bias(net_te$label, net_te$p_dead),
  I = unname(mi_net$estimate[1]), p_I = mi_net$p.value,
  DW = sum(diff(e_net)^2) / sum(e_net^2)
)
write.csv(
  data.frame(
    model = c(names(fit_forms), network),
    n = c(rep(nrow(dd), length(fit_forms)), nrow(net_te)),
    rbind(t(sapply(fit_forms, fit_diag, data = dd, folds = fd)), net_fit),
    range_m = ac$range, block_m = blk, row.names = NULL
  ),
  "03.outputs/diagnostics_fit.csv",
  row.names = FALSE
)
```

**Table 6.** Separability (M), area under the curve (AUC) and logistic fit of each sensor, with Nagelkerke’s R², root mean square error (RMSE), mean absolute error (MAE) and residual autocorrelation (Moran’s I).

| Sensor | M | AUC | Overall accuracy (%) | R² | RMSE | MAE | Moran's I |
|---|---|---|---|---|---|---|---|
| Sentinel-1 VV, statewide map | 0.82 | 0.87 | 87 | 0.48 | 0.27 | 0.16 | 0.43 |
| Sentinel-1 VV, ascending orbit 65 | 0.83 | 0.87 | 87 | 0.50 | 0.27 | 0.15 | 0.43 |
| Sentinel-1 VV, descending orbit 131 | 0.68 | 0.84 | 86 | 0.37 | 0.30 | 0.18 | 0.43 |
| PALSAR-2 L-band HV | 0.84 | 0.86 | 86 | 0.46 | 0.28 | 0.16 | 0.35 |
| PALSAR-2 L-band HH | 0.65 | 0.82 | 86 |  |  |  |  |
| Sentinel-2 red | 0.95 | 0.91 | 85 |  |  |  |  |
| Sentinel-2 NDVI | 0.64 | 0.88 | 77 |  |  |  |  |

**Table S2.** Fit and overfitting diagnostics of the logistic fits and the crown-label network, with Nagelkerke’s R², root mean square error (RMSE), relative RMSE (rRMSE), mean absolute error (MAE), RMSE ratio overfitted above 1.1 (Valbuena et al. 2017; Murphy et al. 2026) and residual autocorrelation (Moran’s I) (\* p ≤ 0.05, \*\* p ≤ 0.01, \*\*\* p ≤ 0.001, \*\*\*\* p ≤ 0.0001).

| Model | n | R² | Hosmer-Lemeshow | Brier | RMSE | rRMSE (%) | MAE | RMSE ratio | Theil's U bias | Moran's I | Durbin-Watson |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Sentinel-1 VV, statewide map | 40 922 | 0.477\*\*\*\* | 1144\*\*\*\* | 0.076 | 0.275 | 32.9 | 0.157 | 1.02 | 0.000 | 0.430\*\*\*\* | 1.26 |
| Sentinel-1 VV, ascending orbit 65 | 40 922 | 0.498\*\*\*\* | 1038\*\*\*\* | 0.073 | 0.270 | 32.3 | 0.151 | 1.02 | 0.000 | 0.429\*\*\*\* | 1.24 |
| Sentinel-1 VV, descending orbit 131 | 40 922 | 0.373\*\*\*\* | 1240\*\*\*\* | 0.090 | 0.299 | 35.8 | 0.185 | 1.01 | 0.000 | 0.428\*\*\*\* | 1.31 |
| GLO-30 surface minus terrain | 40 922 | 0.294\*\*\*\* | 3543\*\*\*\* | 0.101 | 0.318 | 38.0 | 0.211 | 1.04 | 0.000 | 0.519\*\*\*\* | 1.09 |
| PALSAR-2 L-band HV | 40 922 | 0.464\*\*\*\* | 368\*\*\*\* | 0.081 | 0.285 | 34.1 | 0.163 | 1.00 | 0.000 | 0.355\*\*\*\* | 1.38 |
| Two C-band orbits | 40 922 | 0.498\*\*\*\* | 1047\*\*\*\* | 0.073 | 0.270 | 32.3 | 0.151 | 1.02 | 0.000 | 0.429\*\*\*\* | 1.24 |
| L-band HV and HH | 40 922 | 0.474\*\*\*\* | 272\*\*\*\* | 0.081 | 0.284 | 34.0 | 0.161 | 1.00 | 0.000 | 0.336\*\*\*\* | 1.42 |
| C-band and height | 40 922 | 0.515\*\*\*\* | 1339\*\*\*\* | 0.070 | 0.265 | 31.7 | 0.147 | 1.02 | 0.000 | 0.434\*\*\*\* | 1.24 |
| L-band and height | 40 922 | 0.501\*\*\*\* | 1177\*\*\*\* | 0.075 | 0.273 | 32.7 | 0.153 | 1.00 | 0.000 | 0.342\*\*\*\* | 1.41 |
| All five sources | 40 922 | 0.556\*\*\*\* | 662\*\*\*\* | 0.067 | 0.259 | 31.0 | 0.138 | 1.01 | 0.000 | 0.368\*\*\*\* | 1.34 |
| Temp network, blind crown folds | 510 |  |  | 0.092 | 0.303 | 41.9 | 0.138 | 2.13 | 0.012 | 0.269\*\*\*\* | 1.35 |

## Sentinel-2 comparison

```r
# Sentinel-2 top-of-atmosphere and surface reflectance, with Cloud Score+
# https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_HARMONIZED
# https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED
# https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_CLOUD_SCORE_PLUS_V1_S2_HARMONIZED
cs_plus <- ee$ImageCollection("GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED")
e <- as.vector(terra::ext(sev))
strip_ee <- ee$Geometry$Rectangle(
  as.list(unname(e[c(1, 3, 2, 4)])), "EPSG:32605", FALSE
)
s2_src <- c(
  "B3", "B4", "B8A", "B11", "B12", "NDVI", "NDMI", "NDI", "TCG", "TCW"
)
s2_index <- function(img) {
  r <- img$select(c("B2", "B3", "B4", "B8A", "B11", "B12"))$multiply(1e-4)
  nd <- function(a, b, n) r$normalizedDifference(c(a, b))$rename(n)
  tc <- function(w, n) {
    r$multiply(ee$Image$constant(w))$reduce(ee$Reducer$sum())$rename(n)
  }
  ee$Image$cat(list(
    r$select(c("B3", "B4", "B8A", "B11", "B12")),
    nd("B8A", "B4", "NDVI"), nd("B8A", "B11", "NDMI"), nd("B12", "B8A", "NDI"),
    tc(c(-0.2941, -0.243, -0.5424, 0.7276, 0.0713, -0.1608), "TCG"),
    tc(c(0.1511, 0.1973, 0.3283, 0.3407, -0.7117, -0.4559), "TCW")
  ))$updateMask(img$select("cs_cdf")$gte(0.60))
}
clear_days <- function(id, from, to) {
  col <- ee$ImageCollection(id)$filterBounds(strip_ee)$filterDate(from, to)$
    linkCollection(cs_plus, list("cs_cdf"))
  ids <- unlist(col$aggregate_array("system:index")$getInfo())
  ee$ImageCollection(lapply(unique(substr(ids, 1, 8)), function(d) {
    d0 <- as.Date(d, "%Y%m%d")
    col$filterDate(as.character(d0), as.character(d0 + 1))$
      map(s2_index)$mosaic()
  }))
}
toa <- clear_days("COPERNICUS/S2_HARMONIZED", "2016-06-23", "2016-09-01")
sr <- clear_days("COPERNICUS/S2_SR_HARMONIZED", "2016-08-31", "2016-09-01")
s2_img <- ee$Image$cat(list(
  toa$mean(), toa$select("B12")$count()$rename("n_clear"),
  ee$Image(sr$first())$rename(paste0(s2_src, "_sr"))
))
s2_tif <- "02.inputs/derived/landscape_s2_2016.tif"
ee_download(at(s2_img, 10, max = 256L)$unmask(-9999)$toFloat(), sev, s2_tif)
s2r <- terra::rast(s2_tif)
names(s2r) <- c(s2_src, "n_clear", paste0(s2_src, "_sr"))
s2v <- as.data.frame(terra::values(s2r))[as.integer(rownames(land)), ]
s2v[] <- lapply(s2v, function(v) replace(v, which(v <= -9998), NA))

score_opt <- function(x, keep, k = 100) {
  ok <- keep & !is.na(x)
  y <- dead_l[ok]
  x <- x[ok]
  dir <- sign(median(x[y]) - median(x[!y]))
  if (dir == 0) dir <- 1
  s <- score_source(k * dir * x, y)
  c(
    dir = dir, AUC_native = auc_ok(x, y), s,
    thr_native = unname(s["thr"]) * dir / k,
    correct_dead = 1 - unname(s["om_dead"]),
    correct_living = 1 - unname(s["om_living"]),
    clear_days = median(s2v$n_clear[ok])
  )
}
roc_on <- function(x, keep) {
  d <- sign(median(x[keep & dead_l]) - median(x[keep & !dead_l]))
  pROC::roc(
    as.integer(dead_l[keep]), d * x[keep],
    quiet = TRUE, direction = "<"
  )
}
paired <- function(v, keep) {
  t <- pROC::roc.test(
    roc_on(land$VV_pooled, keep), roc_on(s2v[[v]], keep),
    method = "delong", paired = TRUE
  )
  c(D = unname(t$statistic), p = t$p.value)
}
compare <- function(product, cols) {
  keep <- lab_l & !is.na(land$VV_pooled) & !is.na(s2v[[cols[5]]])
  radar <- score_opt(land$VV_pooled, keep, k = 1)
  rbind(
    data.frame(
      product = "Sentinel-1 VV, statewide product", source = "VV_pooled",
      t(radar), D = NA, p = NA
    ),
    data.frame(
      product = product, source = s2_src,
      t(sapply(cols, function(v) score_opt(s2v[[v]], keep))),
      t(sapply(cols, paired, keep = keep))
    )
  )
}
res_s2 <- rbind(
  compare("Sentinel-2 L1C, mean of 23 June to 31 August 2016", s2_src),
  compare("Sentinel-2 L2A, 31 August 2016", paste0(s2_src, "_sr"))
)
res_s2$p_holm <- p.adjust(res_s2$p, "holm")
write.csv(res_s2, "03.outputs/optical_strip.csv", row.names = FALSE)
```

## Model comparison

```r
md <- na.omit(data.frame(
  cell = as.integer(rownames(land))[lab_l], d = as.numeric(dead_l[lab_l]),
  VV65 = land$VV65_pre[lab_l], VV131 = land$VV131_pre[lab_l],
  VVmap = land$VV_pooled[lab_l]
))
north <- terra::xyFromCell(lv, md$cell)[, 2]
md$band <- as.integer(
  cut(north, quantile(north, 0:5 / 5), include.lowest = TRUE)
)
md$cls <- factor(ifelse(md$d == 1, "dead", "living"), c("dead", "living"))

learners <- list(
  logistic = function(tr, par) {
    m <- glm(d ~ VVmap, binomial, tr)
    function(nd) unname(predict(m, nd, type = "response"))
  },
  forest = function(tr, par) {
    m <- ranger::ranger(
      cls ~ VV65 + VV131, tr,
      probability = TRUE, num.trees = 300, mtry = par$mtry,
      min.node.size = par$node, seed = 20261125, num.threads = 1
    )
    function(nd) predict(m, nd, num.threads = 1)$predictions[, "dead"]
  },
  svm = function(tr, par) {
    set.seed(20261125)
    m <- e1071::svm(
      cls ~ VV65 + VV131, tr,
      kernel = "radial", cost = par$cost, gamma = par$gamma,
      probability = TRUE
    )
    function(nd) {
      attr(predict(m, nd, probability = TRUE), "probabilities")[, "dead"]
    }
  },
  boost = function(tr, par) {
    x <- function(d) as.matrix(d[, c("VV65", "VV131")])
    set.seed(20261125)
    m <- xgboost::xgb.train(
      list(
        objective = "binary:logistic", max_depth = par$depth,
        eta = par$eta, nthread = 1
      ),
      xgboost::xgb.DMatrix(x(tr), label = tr$d),
      nrounds = par$rounds
    )
    function(nd) predict(m, xgboost::xgb.DMatrix(x(nd)))
  }
)
held_out <- function(fit, data, folds, par, keep = data$cell) {
  do.call(rbind, parallel::mclapply(sort(unique(folds)), function(k) {
    tr <- data[folds != k & data$cell %in% keep, ]
    te <- data[folds == k, ]
    f <- fit(tr, par)
    data.frame(
      fold = k, cell = te$cell, d = te$d, p = f(te),
      train = rmse(tr$d, f(tr))
    )
  }, mc.cores = 5L))
}
repeated_cv <- function(fit, data, par, k = 10L, reps = 5L) {
  set.seed(20261125)
  mean(sapply(seq_len(reps), function(i) {
    folds <- sample(rep(seq_len(k), length.out = nrow(data)))
    h <- held_out(fit, data, folds, par)
    mean(sapply(split(h, h$fold), function(g) rmse(g$d, g$p)))
  }))
}
tune <- function(fit, data, grid) {
  grid$cv_rmse <- sapply(seq_len(nrow(grid)), function(i) {
    repeated_cv(fit, data, grid[i, ])
  })
  grid
}

set.seed(20261125)
md_svm <- md[sample(nrow(md), 6000L), ]
grids <- list(
  forest = tune(
    learners$forest, md,
    expand.grid(mtry = 1:2, node = c(1, 10, 100, 1000, 5000))
  ),
  svm = tune(
    learners$svm, md_svm,
    expand.grid(cost = c(0.01, 0.1, 1, 10), gamma = c(0.01, 0.1, 1))
  ),
  boost = tune(
    learners$boost, md,
    expand.grid(depth = c(1, 2, 4), eta = c(0.05, 0.3), rounds = c(50, 200))
  )
)
best <- lapply(grids, function(g) g[which.min(g$cv_rmse), ])

runs <- list(
  "Logistic regression" = list(learners$logistic, md, list()),
  "Random forest" = list(learners$forest, md, best$forest),
  "Support vector machine" = list(learners$svm, md_svm, best$svm),
  "Gradient boosting" = list(learners$boost, md, best$boost),
  "Random forest, untuned" = list(learners$forest, md, list(mtry = 1, node = 1))
)
blind <- lapply(runs, function(r) {
  held_out(r[[1]], md, md$band, r[[3]], r[[2]]$cell)
})
model_fit <- do.call(rbind, lapply(names(runs), function(nm) {
  h <- blind[[nm]]
  r <- runs[[nm]]
  te <- sapply(split(h, h$fold), function(g) rmse(g$d, g$p))
  full <- rmse(r[[2]]$d, r[[1]](r[[2]], r[[3]])(r[[2]]))
  data.frame(
    model = nm, n = nrow(h), RMSE_full = full, RMSE_cv = mean(te),
    ratio = mean(te) / full, U_bias = u_bias(h$d, h$p),
    MAE = mean(abs(h$d - h$p)), OA = mean((h$p >= 0.5) == (h$d == 1)),
    dead_correct = mean(h$p[h$d == 1] >= 0.5),
    living_correct = mean(h$p[h$d == 0] < 0.5)
  )
}))
model_fit$setting <- c(
  "None",
  sprintf(
    "Minimum node size %s, %d predictor%s a split", best$forest$node,
    best$forest$mtry, ifelse(best$forest$mtry > 1, "s", "")
  ),
  sprintf("Cost %s, gamma %s", best$svm$cost, best$svm$gamma),
  sprintf(
    "Depth %s, learning rate %s, %s trees", best$boost$depth,
    best$boost$eta, best$boost$rounds
  ),
  "Minimum node size 1, 1 predictor a split"
)
write.csv(model_fit, "03.outputs/model_tuning.csv", row.names = FALSE)

counts <- function(hit, y) {
  c(
    dead_susceptible = sum(hit & y), living_susceptible = sum(hit & !y),
    dead_not = sum(!hit & y), living_not = sum(!hit & !y)
  )
}
model_conf <- data.frame(
  classification = c("Threshold map", names(runs)[2:4]),
  rbind(
    counts(md$VVmap >= thr, md$d == 1),
    t(sapply(blind[2:4], function(h) counts(h$p >= 0.5, h$d == 1)))
  )
)
write.csv(model_conf, "03.outputs/model_confusion.csv", row.names = FALSE)

sensors <- list(
  "Sentinel-1 VV, statewide map" = land$VV_pooled,
  "Sentinel-1 VV, ascending orbit 65" = land$VV65_pre,
  "Sentinel-1 VV, descending orbit 131" = land$VV131_pre,
  "PALSAR-2 L-band HV" = land$HV_pre, "PALSAR-2 L-band HH" = land$HH_pre,
  "Sentinel-2 red" = s2v$B4, "Sentinel-2 NDVI" = s2v$NDVI
)
class_stats <- do.call(rbind, lapply(names(sensors), function(nm) {
  x <- sensors[[nm]]
  ok <- lab_l & !is.na(x) & !is.na(land$VV_pooled)
  a <- x[ok & dead_l]
  b <- x[ok & !dead_l]
  data.frame(
    sensor = nm,
    n_dead = length(a), mean_dead = mean(a), sd_dead = sd(a),
    n_living = length(b), mean_living = mean(b), sd_living = sd(b),
    p = wilcox.test(a, b)$p.value
  )
}))
write.csv(class_stats, "03.outputs/class_statistics.csv", row.names = FALSE)
```

**Table 4.** Mean and standard deviation (SD) of each sensor, including PALSAR-2 L-band radar and the normalized difference vegetation index (NDVI), in attacked and unattacked stands, with radar in decibels (dB) and Wilcoxon rank-sum significance (\* p ≤ 0.05, \*\* p ≤ 0.01, \*\*\* p ≤ 0.001, \*\*\*\* p ≤ 0.0001).

| Sensor | Attacked, M (SD) | Unattacked, M (SD) |
|---|---|---|
| Sentinel-1 VV, statewide map | -7.72 (0.52)\*\*\*\* | -9.08 (1.14) |
| Sentinel-1 VV, ascending orbit 65 | -7.71 (0.58)\*\*\*\* | -9.24 (1.26) |
| Sentinel-1 VV, descending orbit 131 | -7.76 (0.59)\*\*\*\* | -8.92 (1.11) |
| PALSAR-2 L-band HV | -12.83 (1.43)\*\*\*\* | -16.80 (3.27) |
| PALSAR-2 L-band HH | -7.54 (1.14)\*\*\*\* | -9.72 (2.20) |
| Sentinel-2 red | 0.043 (0.007)\*\*\*\* | 0.061 (0.012) |
| Sentinel-2 NDVI | 0.704 (0.054)\*\*\*\* | 0.609 (0.096) |

**Table 5.** Confusion matrices of the threshold map and three models, with user’s (UA) and producer’s (PA) accuracy.

|  | Reference |  |  |  |  |
|---|---|---|---|---|---|
|  |  |  | Attacked | Unattacked | UA (%) |
| Threshold map | Map | Susceptible | 30 219 | 1 488 | 95.3 |
|  |  | Not susceptible | 3 956 | 5 259 | 57.1 |
|  |  | PA (%) | 88.4 | 77.9 |  |
| Random forest | Map | Susceptible | 32 924 | 2 865 | 92.0 |
|  |  | Not susceptible | 1 251 | 3 882 | 75.6 |
|  |  | PA (%) | 96.3 | 57.5 |  |
| Support vector machine | Map | Susceptible | 33 195 | 3 391 | 90.7 |
|  |  | Not susceptible | 980 | 3 356 | 77.4 |
|  |  | PA (%) | 97.1 | 49.7 |  |
| Gradient boosting | Map | Susceptible | 32 972 | 2 889 | 91.9 |
|  |  | Not susceptible | 1 203 | 3 858 | 76.2 |
|  |  | PA (%) | 96.5 | 57.2 |  |

**Table 7.** Model diagnostics, with full and cross-validated root mean square error (RMSE), Theil’s U bias, mean absolute error (MAE), overall accuracy (OA) and producer’s accuracy (PA).

| Model | Hyperparameters | Full RMSE | Cross-validated RMSE | RMSE ratio | Theil's U bias | MAE | OA (%) | PA, attacked (%) | PA, unattacked (%) |
|---|---|---|---|---|---|---|---|---|---|
| Logistic regression | None | 0.275 | 0.280 | 1.02 | 0.0003 | 0.166 | 89.1 | 97.2 | 48.1 |
| Random forest | Minimum node size 1000, 2 predictors a split | 0.259 | 0.273 | 1.05 | 0.0005 | 0.150 | 89.9 | 96.3 | 57.5 |
| Support vector machine | Cost 1, gamma 0.01 | 0.272 | 0.278 | 1.02 | 0.0001 | 0.160 | 89.3 | 97.1 | 49.7 |
| Gradient boosting | Depth 4, learning rate 0.05, 200 trees | 0.261 | 0.273 | 1.05 | 0.0005 | 0.149 | 90.0 | 96.5 | 57.2 |
| Random forest, untuned | Minimum node size 1, 1 predictor a split | 0.104 | 0.289 | 2.78 | 0.0006 | 0.148 | 89.2 | 95.8 | 55.5 |

## Matanuska-Susitna survey

```r
predictor_image <- function(crs = "EPSG:3338") {
  at3 <- function(img, m) at(img, m, crs, 4096L)
  ee$Image$cat(list(
    at3(dtm, 10), at3(glo, 30), at3(arctic, 10),
    at3(lband(2007, 2010, "2007"), 25), at3(lband(2015, 2016, "2015"), 25),
    orbit_mean(65L, eras$pre, "VV65"), orbit_mean(131L, eras$pre, "VV131")
  ))
}
pull_cells <- function(smp, img, crs = "EPSG:3338") {
  batches <- split(seq_len(nrow(smp)), ceiling(seq_len(nrow(smp)) / 1000))
  got <- dplyr::bind_rows(lapply(batches, function(b) {
    pts <- ee$FeatureCollection(lapply(b, function(i) {
      list(
        type = "Feature", properties = list(cell = smp$cell[i]),
        geometry = list(type = "Point", coordinates = c(smp$lon[i], smp$lat[i]))
      )
    }))
    z <- img$reduceRegions(
      collection = pts, reducer = ee$Reducer$first(),
      scale = 90, crs = crs, tileScale = 16
    )$getInfo()$features
    dplyr::bind_rows(lapply(z, function(q) {
      Filter(Negate(is.null), q$properties)
    }))
  }))
  got[match(smp$cell, got$cell), setdiff(names(got), "cell")]
}
region_sample <- function(region, img = predictor_image(), n = 20000,
                          reach = 10000, seed = 20261013) {
  bor <- sf::st_geometry(reg_sf[reg_sf$region == region, ])
  r <- grid_over(bor, 90, "EPSG:3338")
  box <- sf::st_as_sf(terra::as.polygons(terra::ext(r), crs = "EPSG:3338"))
  sb <- read_damage(">= 2014", "SURVEY_YEAR, HOST_CODE, PERCENT_MID")
  sb <- sb[lengths(sf::st_intersects(sb, box)) > 0, ]
  ws <- sb[sb$HOST_CODE == 94 & sb$SURVEY_YEAR %in% 2016:2024, ]
  fl <- sf::st_read(gdb, quiet = TRUE, query = paste(
    "SELECT SURVEY_YEAR, Shape FROM SURVEYED_AREAS_FLAT_AllYears_AK_Rgn10",
    "WHERE SURVEY_YEAR BETWEEN 2016 AND 2024"
  ))

  burn <- function(x, onto = r, value = 1, ...) {
    terra::rasterize(terra::vect(x), onto, field = value, ...)
  }
  val <- function(x) terra::values(x)[, 1]
  year <- terra::setValues(r, NA_integer_)
  for (y in 2024:2016) {
    year <- burn(ws[ws$SURVEY_YEAR == y, ], year, y, update = TRUE)
  }
  pct <- terra::setValues(r, 0)
  for (p in sort(unique(ws$PERCENT_MID))) {
    pct <- burn(ws[ws$PERCENT_MID == p, ], pct, p, update = TRUE)
  }
  con <- val(conifer_on(r))
  ok <- which(
    val(burn(bor, background = 0)) == 1 &
      val(burn(strip_poly, background = 0)) == 0 &
      val(burn(fl, background = 0)) == 1 & con >= 5
  )
  v <- data.frame(
    cell = ok, year = val(year)[ok], pct = val(pct)[ok],
    marked = val(burn(sb, background = 0))[ok], conifer = con[ok]
  )

  set.seed(seed)
  hit <- which(!is.na(v$year))
  dead <- v[sample(hit, min(n, length(hit))), ]
  dead$dist <- 0
  free <- which(v$marked == 0)
  living <- v[sample(free, min(4 * n, length(free))), ]
  pts <- sf::st_as_sf(
    data.frame(terra::xyFromCell(r, living$cell)),
    coords = c("x", "y"), crs = 3338
  )
  nearest <- ws[sf::st_nearest_feature(pts, ws), ]
  living$dist <- as.numeric(sf::st_distance(pts, nearest, by_element = TRUE))
  smp <- rbind(dead, head(living[living$dist <= reach, ], n))
  smp[, c("x", "y")] <- terra::xyFromCell(r, smp$cell)
  ll <- sf::st_as_sf(smp, coords = c("x", "y"), crs = 3338) |>
    sf::st_transform(4326) |>
    sf::st_coordinates()
  smp$lon <- ll[, 1]
  smp$lat <- ll[, 2]
  smp <- smp[order(round(smp$x / 20000), smp$y), ]
  cbind(smp, pull_cells(smp, img))
}

ms <- region_sample("matsu")
ms$dead <- !is.na(ms$year)
ms$HV_2015 <- 10 * log10(ms$HV_2015)
matsu <- sapply(c("VV65", "VV131", "HV_2015"), function(v) {
  auc_ok(ms[[v]], ms$dead)
})
```

**Table 3.** Area under the curve (AUC) of each sensor, including PALSAR-2 L-band radar, ranking attacked above unattacked stands on the 2021 severity map (Zwieback et al. 2024b) and 2016–2024 aerial survey.

| Sensor | Severity map | Matanuska-Susitna survey |
|---|---|---|
| Sentinel-1 VV, statewide map | 0.87 |  |
| Sentinel-1 VV, ascending orbit 65 | 0.87 | 0.65 |
| Sentinel-1 VV, descending orbit 131 | 0.84 | 0.63 |
| PALSAR-2 L-band HV | 0.86 | 0.72 |

## Survey validation

```r
pooled_region <- lapply(names(regions), region_sample, img = pooled, n = 5000)
names(pooled_region) <- names(regions)
region_auc <- sapply(pooled_region, function(s) {
  s$dead <- !is.na(s$year)
  seen <- !is.na(s$VV)
  roc <- pROC::roc(
    s$dead[seen], s$VV[seen],
    levels = c(FALSE, TRUE), direction = "<", quiet = TRUE
  )
  ci <- as.numeric(pROC::ci.auc(roc, method = "delong"))
  c(
    dead = sum(s$dead & seen), living = sum(!s$dead & seen),
    AUC_VV = auc_ok(s$VV, s$dead),
    VV_dead = mean(s$VV[s$dead], na.rm = TRUE),
    VV_living = mean(s$VV[!s$dead], na.rm = TRUE),
    above_dead = mean(s$VV[s$dead] >= thr, na.rm = TRUE),
    above_living = mean(s$VV[!s$dead] >= thr, na.rm = TRUE),
    years = length(unique(s$year[s$dead])), AUC_lo = ci[1], AUC_hi = ci[3]
  )
})
write.csv(region_auc, "03.outputs/statewide_regions.csv")
```

**Table 9.** Statewide map against aerial detection survey, with attacked forest inside a 2016–2024 spruce beetle polygon, unattacked forest surveyed within 10 km but never inside one, area under the curve (AUC) and 95% confidence interval (CI).

|  | Rated susceptible (%) |  |  | Mean VV backscatter (dB) | Cells sampled |  |  |  |
|---|---|---|---|---|---|---|---|---|
| Region | Attacked | Unattacked | AUC | 95% CI | Attacked | Unattacked | Attacked | Unattacked |
| Kenai Peninsula | 79 | 47 | 0.71 | [0.70, 0.72] | -7.9 | -8.4 | 4 998 | 4 900 |
| Matanuska-Susitna | 75 | 40 | 0.72 | [0.71, 0.73] | -7.8 | -8.7 | 5 000 | 4 995 |
| Interior | 30 | 19 | 0.60 | [0.59, 0.62] | -8.7 | -9.0 | 5 000 | 4 147 |

## Susceptible area

```r
a90 <- ee$Image(asset_id)
thr100 <- round(100 * thr)
seen <- a90$select("scenes")$unmask(0)$gt(0)
sus90 <- a90$select("VV")$unmask(0)$gte(thr100)$And(seen)
forest <- a90$select("forest")$divide(100)
km_img <- ee$Image$cat(list(
  a90$select(list("VV", "scenes"))$divide(100),
  forest$unmask(0),
  forest$multiply(sus90)$unmask(0)$rename("susceptible")
))$reduceResolution(ee$Reducer$mean(), maxPixels = 256L)

box <- c(xmin = -170, ymin = 54, xmax = -129, ymax = 71.5)
box <- sf::st_transform(sf::st_as_sfc(sf::st_bbox(box, crs = 4326)), 3338)
state_tif <- "02.inputs/derived/statewide_1km.tif"
ee_download(km_img, grid_over(box, 1000, "EPSG:3338"), state_tif, rows = 500)
state <- terra::mask(terra::rast(state_tif), terra::vect(ak_sf))
names(state) <- c("VV", "scenes", "forest", "susceptible")

state_area <- do.call(rbind, lapply(c(names(regions), "alaska"), function(nm) {
  v <- if (nm == "alaska") {
    as.data.frame(terra::values(state))
  } else {
    outline <- terra::vect(reg_sf[reg_sf$region == nm, ])
    terra::extract(state, outline, ID = FALSE)
  }
  v <- v[!is.na(v$forest) & v$forest > 0, ]
  data.frame(
    region = nm, forest_km2 = sum(v$forest),
    susceptible_km2 = sum(v$susceptible, na.rm = TRUE),
    scenes = median(v$scenes, na.rm = TRUE)
  )
}))
write.csv(state_area, "03.outputs/statewide_area.csv", row.names = FALSE)
```

**Table 8.** Forest (conifer top cover ≥ 5% in 2015, or LANDFIRE spruce where that was missing) and susceptible forest (VV ≥ -8.24 decibels) by region, with median Sentinel-1 scenes per forest cell.

| Region | Forest (km²) | Susceptible (km²) | Susceptible (%) | Scenes |
|---|---|---|---|---|
| Kenai Peninsula | 9 347 | 5 603 | 60 | 49 |
| Matanuska-Susitna | 17 750 | 8 381 | 47 | 57 |
| Interior | 70 639 | 10 105 | 14 | 69 |
| Alaska | 446 963 | 81 945 | 18 | 55 |

<img src="03.outputs/figures/figure3.png" width="100%" alt="Figure 3">

**Figure 3** Forest rated susceptible per 1 km cell, from none (grey) to all (dark blue), with sparse forest (pale grey), unmapped southeast Alaska (darker grey), survey regions (black), Copper River basin (dashed) and validation strip (frame).

## Release

```r
rated <- ee$Image(1)$add(a90$select("VV")$unmask(0)$gte(thr100))$
  where(a90$select("scenes")$unmask(0)$eq(0), 3)
class_img <- a90$select("forest")$unmask(0)$gt(0)$multiply(rated)$add(1)$
  clip(ak)$rename("class")$toByte()
class_asset <- sub("_v4$", "_class_v4", asset_id)
ee$batch$Export$image$toAsset(
  image = class_img, description = basename(class_asset),
  assetId = class_asset, region = ak_box, crs = "EPSG:3338",
  crsTransform = list(90, 0, 0, 0, -90, 0), maxPixels = 1e10,
  pyramidingPolicy = list(.default = "mode")
)$start()
public <- reticulate::dict(
  readers = list(), writers = list(), all_users_can_read = TRUE
)
for (a in c(asset_id, class_asset)) ee$data$setAssetAcl(a, public)

grid <- ee$data$getAsset(asset_id)$bands[[1]]$grid
x0 <- grid$affineTransform$translateX
y1 <- grid$affineTransform$translateY
r90 <- terra::rast(
  xmin = x0, xmax = x0 + 90 * grid$dimensions$width,
  ymin = y1 - 90 * grid$dimensions$height, ymax = y1,
  resolution = 90, crs = "EPSG:3338"
)
forested <- a90$select(c("VV", "forest"))$
  updateMask(a90$select("forest")$gt(0))
full_tiles <- ee_tiles(forested$clip(ak)$unmask(-32768L), r90, 2000, 2000)
class_filled <- ee$Image(class_asset)$unmask(0L, FALSE)
class_tiles <- ee_tiles(class_filled, r90, 4800, 4800)

full_tif <- "03.outputs/sbsa-v1/sbsa_90m_v1.tif"
class_tif <- "03.outputs/sbsa-v1/sbsa_class_v1.tif"
cog <- c("COMPRESS=DEFLATE", "BIGTIFF=IF_SAFER", "NUM_THREADS=ALL_CPUS")
cog_mean <- c(cog, "PREDICTOR=2", "RESAMPLING=AVERAGE")

vrt <- tempfile(fileext = ".vrt")
sf::gdal_utils("buildvrt", full_tiles, vrt, quiet = TRUE)
x <- readLines(vrt)
tags <- c(
  "<Description>VV</Description><Scale>0.01</Scale><Offset>0</Offset>",
  "<Description>forest</Description>"
)
for (i in 1:2) {
  band <- sprintf('(<VRTRasterBand dataType="Int16" band="%d"[^>]*>)', i)
  x <- sub(band, paste0("\\1", tags[i]), x)
}
writeLines(x, vrt)
sf::gdal_utils(
  "translate", vrt, full_tif,
  options = c("-of", "COG", rbind("-co", cog_mean)),
  quiet = TRUE
)

cvrt <- tempfile(fileext = ".vrt")
sf::gdal_utils(
  "buildvrt", class_tiles, cvrt,
  options = c("-srcnodata", "0", "-vrtnodata", "0"), quiet = TRUE
)
cl <- terra::rast(cvrt)
levels(cl) <- data.frame(id = 1:4, class = c(
  "no forest", "forest below threshold", "susceptible",
  "forest, no radar scene"
))
terra::coltab(cl) <- data.frame(
  value = 1:4, col = c("#f0f0f0", "#a1d99b", "#d7301f", "#9e9ac8")
)
terra::writeRaster(
  cl, class_tif,
  filetype = "COG", datatype = "INT1U", NAflag = 0,
  gdal = c(cog, "RESAMPLING=NEAREST")
)
```

<a href="https://srmurphy.projects.earthengine.app/view/spruce-beetle-susceptibility-map"><img src="03.outputs/figures/earth-engine-app.png" width="100%" alt="Earth Engine app"></a>

**Earth Engine app** Susceptibility classes at 90 m around Cook Inlet, Alaska.

Public asset, `projects/srmurphy/assets/sbsa/sbsa_class_v1`, drawn in the [viewer](https://srmurphy.projects.earthengine.app/view/spruce-beetle-susceptibility-map).

Published files, [`sbsa_90m_v1.tif`](03.outputs/sbsa-v1/sbsa_90m_v1.tif) and [`sbsa_class_v1.tif`](03.outputs/sbsa-v1/sbsa_class_v1.tif), also in Zenodo at https://doi.org/10.5281/zenodo.24750105.
