#--------------------------------------------------------------------------------------
# This file contains a function based on the hillslope wizards developed
# by Ralf Loritz (2014). The function is used to infer a representative hillslope from
# provided .tif files.

# Load required packages
library(Catflow)
library('ggplot2')
library('WVPlots')
library("raster")
library('sf')
library(randomcoloR)
library(RColorBrewer)
library(viridis)

source('CustomPlottingFunctions.R')
source("hillslope_method.R")

make_geometry_representative_hillslope <- function(params,data_paths) {
  
    #import spatial data
    flow_accum <- raster(data_paths$flow_accumulation)
    hillslopes <- raster(data_paths$hillslopes)
    elev_2_river <- raster(data_paths$elev2river)
    dist_2_river <- raster(data_paths$dist2river)
    dem <- raster(data_paths$filled_dem)
    aspect <- raster(data_paths$aspect)
    river_id <- raster(data_paths$river_id)
    # Handle optional soil raster
    if (!is.null(data_paths$soil) && file.exists(data_paths$soil)) {
        soil <- raster(data_paths$soil)
        soil_proj <- projectRaster(soil, crs = crs(elev_2_river), method = "ngb")
    } else {
        soil <- NULL
        soil_proj <- NULL
    }

    # Handle optional landuse raster
    if (!is.null(data_paths$landuse) && file.exists(data_paths$landuse)) {
        landuse <- raster(data_paths$landuse)
    } else {
        landuse <- NULL
    }

    # Read Geopackage if available
 #   hill_gpkg_df <- NULL
  #  if (!is.null(data_paths$hillslopes_vect) && file.exists(data_paths$hillslopes_vect)) {
  #      hillslope_gpkg <- st_read(data_paths$hillslopes_vect, quiet = TRUE)
  #      hill_gpkg_df <- as.data.frame(hillslope_gpkg)
   # }
    
    # plot spatial data
    system("mkdir /out/plots")
    system("chmod 777 /out/plots")

    pdf("/out/plots/spatial_data.pdf")

    n_ids <- length(unique(values(hillslopes)))
    cols <- distinctColorPalette(n_ids)  # generates well-separated colors
    plot(hillslopes, col = cols, main = "Basin")
    plot(river_id,
        col = c(NA, "blue"),   # NA = no color, 1 = blue
        breaks = c(0, 0.5, 1.5),
        legend = FALSE,
        main = "River Network")

    # Continuous
    plot(aspect, col = viridis(100, option = "plasma"), main = "Aspect")
    plot(flow_accum, col = viridis(100, option = "magma"), main = "Flow Accumulation")
    plot(dem, col = viridis(100, option = "viridis"), main = "DEM")
    plot(elev_2_river, col = viridis(100, option = "cividis"), main = "Elevation to River")
    plot(dist_2_river, col = viridis(100, option = "inferno"), main = "Distance to River")

    plot(dem, col = gray.colors(100, start = 0.9, end = 0.1),
        main = "DEM with River Network",legend=TRUE)
    plot(river_id, col = "blue", add = TRUE, lwd = 2,legend=FALSE)

    # Soil (categorical)
    if (!is.null(soil)) {
        plot(soil, col = brewer.pal(8, "Dark2"), main = "Soil Properties")
    }

        # Landuse (categorical)
    if (!is.null(landuse)) {
        plot(landuse, col = brewer.pal(8, "Dark2"), main = "Landuse Properties")
    }
 
    dev.off()

    # project path CATFLOW/in/
    project.path <- "/out/CATFLOW/in/hillgeo"
    system("mkdir -p /out/CATFLOW/in/")
    system("mkdir -p  /out/CATFLOW/in/hillgeo")
    system("mkdir -p  /out/CATFLOW/in/soil") 
    system("chmod 777 /out/CATFLOW")
    system("chmod 777 /out/CATFLOW/in")
    system("chmod 777  /out/CATFLOW/in/hillgeo")
    system("chmod 777  /out/CATFLOW/in/soil")

    # transform hillslope to point table
    hillslope_data_frame <- rasterToPoints(hillslopes)

    # create a list of the input maps
    li_spatial <- list(
        "accum" = flow_accum,
        "hillslopes" = hillslopes,
        "dem" = dem,
        "dist2river" = dist_2_river,
        "elev2river" = elev_2_river,
        "aspect" = aspect,
        "hillslope_table" = hillslope_data_frame,
        "stream_id" = river_id,
        "landuse" = landuse, # will be NULL if not available
        "soil" = soil_proj # will be NULL if not available
    )

    # Select a hillslope from the hillslope raster map (integer value) - halfbasins file
    hillslope_nr <- params$hillslope_id

    # Run hillslope function. no_rf= Percentage of no flow area for region with almost no slope
    # min_dist = minimum number of cells within a hillslope; freedom= freedom of spline function
    pdf("/out/plots/hillslope_plots.pdf")

    hill <- hillslope_tool(
        hillslope_nr, li_spatial, plot_hillslope_width = TRUE, plot_2d_catena = TRUE,
        no_rf = params$no_flow_area, min_dist = params$min_cells,
        min_area = params$min_area, freedom = params$freedom
    )

    dev.off()

    short_rep_hill <- hill$short_rep_hill
    # save as RDS (and optionally as RData)
    save(hill, file = file.path("/out/CATFLOW/", "hill.RData"))
    save(short_rep_hill, file = file.path("/out/CATFLOW/", "shorthill.RData"))

    if (!is.null(hill)) {
        pdf("/out/plots/energy_distribution.pdf")
        Data <- data.frame(Distance = hill$all_dist$dist2river, Elevation = hill$all_elev$elev2river)
        ScatterHist(
          Data, "Distance", "Elevation", title = "Energy distribution plot", hill = hill,
          smoothmethod = "none", contour = FALSE, point_color = "#006d2c",
          hist_color = "#6baed6", density_color = "red", point_alpha = 0.05,
          minimal_labels = TRUE
        ) + theme_bw()
        dev.off()
        # Also save as JPEG
        jpeg("/out/plots/energy_distribution.jpg")
        ScatterHist(
          Data, "Distance", "Elevation", title = "Energy distribution plot", hill = hill,
          smoothmethod = "none", contour = FALSE, point_color = "#006d2c",
          hist_color = "#6baed6", density_color = "red", point_alpha = 0.05,
          minimal_labels = TRUE
        ) + theme_bw()
        dev.off()
        # Also save as JPEG with higher quality and resolution
        jpeg("/out/plots/energy_distribution_hq.jpg", width = 4000, height = 3000, res = 600, quality = 100)
        ScatterHist(
          Data, "Distance", "Elevation", title = "Energy distribution plot", hill = hill,
          smoothmethod = "none", contour = FALSE, point_color = "#006d2c",
          hist_color = "#6baed6", density_color = "red", point_alpha = 0.05,
          minimal_labels = TRUE
        ) + theme_bw()
        dev.off()

        #create slope.list for Catflow function make.geometry
        # turn around hillslope catena left to right
        hill$short_rep_hill$east <- rev(hill$short_rep_hill$east)                            # East
        hill$short_rep_hill$north <- rev(hill$short_rep_hill$north)                          # North
        hill$short_rep_hill$short_elev <- rev(hill$short_rep_hill$short_elev)            # Elev 
        hill$short_rep_hill$short_width <- rev(hill$short_rep_hill$short_width)            #Width
        hill$short_rep_hill$short_width_corr <- rev(hill$short_rep_hill$short_width_corr)            #Width

        # rectangle, get hillslope width w : A/length = w
        w <- hill$area / hill$short_rep_hill$short_dist[length(hill$short_rep_hill$short_dist)]

        # assign homogenous width to hill object if constant_width parameter is true
        if (params$constant_width) {
            hill$short_rep_hill$short_width_corr <- rep(c(w), length(hill$short_rep_hill$short_dist))    # Width
        }

        # Assign values to x based on the value of params$hill_type
        if (params$hill_type == "constant") {
        htyp <- 1
        } else if (params$hill_type == "cake") {
        htyp <- 2
        } else if (params$hill_type == "variable") {
        htyp <- 3
        } 
        
        # slope.list as input for make_geometry
        topo <- list(
            xh = hill$short_rep_hill$east,              # East
            yh = hill$short_rep_hill$north,             # North
            zh = hill$short_rep_hill$short_elev,        # Elev
            bh = hill$short_rep_hill$short_width_corr,  # Width
            dist = hill$short_rep_hill$short_dist,
            tot.area = hill$area,                       # Area
            htyp = htyp,                                   # Hillslope type
            dyy = params$depth,                                    # Thickness of profile [m] average of drillings 2.1 m
            xsi = seq(0, 1, length = max(hill$short_rep_hill$short_dist) + 1),  # in order to get every 1m a node length of hillslope + 1             # discretitation
            eta =  c(seq(0,0.625,length=6),seq(0.7,0.85, length=3),seq(0.875,1, length=6)),       # eta starts at the bottom, upper 50 cm, dx=10cm, 50-400cm dx=25 cm
            out.file = "rep_hill.geo"           # outpath
        )

      #  if (!is.null(hill_gpkg_df) && params$hillslope_id != -1) {
       #     precid_val <- hill_gpkg_df$hillslope_new_id[hill_gpkg_df$hillslope_id == params$hillslope_id][1]
      #      if (is.na(precid_val)) precid_val <- 1
       # } else {
      #      precid_val <- 1
       # }
        # make geometry from hillslope parameters
        hid <- abs(hillslope_nr)
        out.geom <- make.geometry(topo,numh =hid, make.output = TRUE, project.path = project.path)

        pdf("/out/plots/geometry.pdf")
        plot.catf.grid(out.geom$sko, out.geom$hko, val=out.geom$hko,boundcol = 1)
        dev.off()

        # Only execute if soil file exists - not tested yet in workflows
        if (!is.null(data_paths$soil) && file.exists(data_paths$soil)) {
        stopifnot(is.numeric(out.geom$xsi), length(out.geom$xsi) > 0)
        hrh <- hill$short_rep_hill
        if (!("short_dist" %in% names(hrh)) || !("soil" %in% names(hrh))) {
        stop("hill$short_rep_hill must contain 'short_dist' and 'soil' columns.")
        }
        if (!any(!is.na(hrh$soil))) {
        stop("No non-NA soils found in hill$short_rep_hill$soil.")
        }
        # 1) Relative position of segments (0..1), let the distance segments start with zero
        short_distances = hrh$short_dist
        if (length(short_distances) == 0 || !isTRUE(short_distances[1] == 0)) {
        short_distances <- c(0, short_distances)
        }
        x_rel_seg <- short_distances / max(short_distances, na.rm = TRUE)
    
        # 2) Ensure surface nodes (xsi) are sorted and remember original order (not strictly needed for files)
        ord <- order(out.geom$xsi)
        xsi_sorted <- out.geom$xsi[ord]

        # 3) Nearest segment per node (fast, no loops)
        iL <- pmax(1L, pmin(findInterval(xsi_sorted, x_rel_seg), length(x_rel_seg) - 1L))
        iR <- iL + 1L
        
        choose_right <- abs(xsi_sorted - x_rel_seg[iR]) < abs(xsi_sorted - x_rel_seg[iL])
        nearest_idx <- ifelse(choose_right, iR, iL)

        soil_flipped <- rev(hrh$soil) # flip soil to ensure zero point at upper left corner (same logic as xsi)
        soil_vec_sorted <- soil_flipped[nearest_idx]

        # Handle possible NA soils by simple forward/back fill
        if (anyNA(soil_vec_sorted)) {
        # forward fill then backward fill
        for (k in seq_along(soil_vec_sorted)) {
            if (is.na(soil_vec_sorted[k]) && k > 1) soil_vec_sorted[k] <- soil_vec_sorted[k-1]
        }
        for (k in length(soil_vec_sorted):1) {
            if (is.na(soil_vec_sorted[k]) && k < length(soil_vec_sorted)) soil_vec_sorted[k] <- soil_vec_sorted[k+1]
        }
        # if still NA (all were NA), stop
        if (anyNA(soil_vec_sorted)) stop("Soil mapping produced only NA values after fill.")
        }

        # 4) Build node "cells" (intervals) via midpoints between xsi nodes
        #    bounds has length N+1: [0, midpoint(1-2), ..., midpoint(N-1 - N), 1]
        N <- length(xsi_sorted)
        if (N == 1L) {
        bounds <- c(0.0, 1.0)
        } else {
        mids <- head(xsi_sorted, -1) + diff(xsi_sorted) / 2
        bounds <- c(0.0, mids, 1.0)
        }

        # 5) Collapse consecutive nodes with the same soil into bands
        r <- rle(soil_vec_sorted)
        run_lengths <- r$lengths
        run_values  <- r$values

        # Start indices of runs in 1..N
        run_starts <- cumsum(c(1, head(run_lengths, -1)))
        run_ends   <- cumsum(run_lengths)

        # Each run spans [bounds[start], bounds[end+1]]
        xsi_min_vec <- round(bounds[run_starts],3)
        xsi_max_vec <- round(bounds[run_ends + 1],3)
        soil_id_vec <- run_values

        # 6) Compose file content
        #    IMPORTANT: header should list the number of bands (intervals), not unique soils,
        #    because a soil may appear in multiple disjoint bands.
        num_bands <- length(soil_id_vec)
        file_content <- paste(num_bands, "0")  # your existing "N 0" header

        # Append one line per band: "0.0 1.0 <xsi_min> <xsi_max> <soil_id>"
        # Match your formatting (one decimal); adjust to "%.3f" if you want finer granularity.
        lines <- sprintf("0.0 1.0 %.2f %.2f %s",
                        xsi_min_vec, xsi_max_vec, as.character(soil_id_vec))

        file_content <- paste(file_content, paste(lines, collapse = "\n"), sep = "\n")

        # 7) (Optional) write to file
        writeLines(file_content, "/out/CATFLOW/in/soil/soil.dat")  # or your desired path
        }

        # save output of make.geometry() for use in other tools
        saveRDS(out.geom, file = "/out/geom.Rds")
        # write mulipliers file
        system("mkdir -p /out/CATFLOW/in/")
        system("mkdir -p  /out/CATFLOW/in/soil")
        system("chmod 777 /out/CATFLOW")
        system("chmod 777 /out/CATFLOW/in")
        system("chmod 777  /out/CATFLOW/in/soil")

        #defaults to 1 change manually if detailed soil data is available   
        fact_mult <- 1
        write.facmat(
        output.file = "/out/CATFLOW/in/soil/ksmult0.dat", et=out.geom$eta, xs=out.geom$xsi,
        fac = fact_mult
        )
        write.facmat(
            output.file = "/out/CATFLOW/in/soil/thsmult0.dat", et=out.geom$eta, xs=out.geom$xsi,
            fac = fact_mult
        )

        # write surface nodes file
        system("mkdir -p  /out/CATFLOW/in/landuse")
        system("chmod 777  /out/CATFLOW/in/landuse")

        if (params$precip_distributed) {
            precid_val <- abs(hillslope_nr)
        }else {
            precid_val <- 1
        }

        if (params$clim_distributed) {
            climid_val <- abs(hillslope_nr)
        }else {
            climid_val <- 1
        }

        if (!is.null(data_paths$landuse) && file.exists(data_paths$landuse)) {
        hrh <- hill$short_rep_hill
        x_rel_seg <- hrh$short_dist / max(hrh$short_dist)
        # 2) For every surface node, find nearest segment index
        nearest_seg_idx <- sapply(out.geom$xsi, function(x) which.min(abs(x_rel_seg - x)))

        # 3) Take the landuse ID from the segment table
        landuse_vec <- hrh$landuse[nearest_seg_idx]

        landuse_vec = rev(landuse_vec)  # Reverse to match CATFLOW orientation

        write.surface.pob(output.file = "/out/CATFLOW/in/landuse/surface.pob", 
                  xs = out.geom$xsi, lu = landuse_vec, precid = precid_val, climid = climid_val, 
                  windid = rep(1, 4))

         } else {
        # if no landuse map is provided, assign default landuse id 1      
        write.surface.pob(output.file = "/out/CATFLOW/in/landuse/surface.pob", 
                  xs = out.geom$xsi, lu = 1, precid = precid_val, climid = climid_val, 
                  windid = rep(1, 4))
         }

        # return to use in workflows - commented to avoid issues with large objects in logs (Quick and dirty solution)
        #return(out.geom)

    } else {
        stop("Hillslope tool did not return a valid hill object.")
    }
}
