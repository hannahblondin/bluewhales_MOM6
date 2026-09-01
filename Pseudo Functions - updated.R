############################################################
# Modern CRW / absence-point functions
#
# Replaces:
#   sp
#   maptools
#   raster
#   adehabitatLT
#
# With:
#   sf
#   rnaturalearth
#   dplyr
############################################################

library(sf)
library(dplyr)
library(rnaturalearth)

# Use spherical geometry for lon/lat operations
sf::sf_use_s2(TRUE)


############################################################
# Helper functions
############################################################

# Standardize longitude column to "lon"
standardize_lon <- function(x) {
  
  if ("long" %in% names(x) && !"lon" %in% names(x)) {
    names(x)[names(x) == "long"] <- "lon"
  }
  
  if (!all(c("lon", "lat") %in% names(x))) {
    stop("Data must contain longitude and latitude columns named lon/long and lat.")
  }
  
  x
}


# Calculate trajectory quantities formerly obtained from
# adehabitatLT::as.ltraj()
#
# IMPORTANT:
# The original CRW calculated distance directly from lon/lat
# coordinates and then added those values back to lon/lat.
# Therefore these distances are in decimal degrees.
#
# This preserves that original CRW behavior.
calculate_trajectory <- function(tag) {
  
  tag <- standardize_lon(tag)
  n <- nrow(tag)
  if (n < 2) {
    stop("Trajectory must contain at least 2 locations.")
  }
  
  # movement from point i -> i + 1
  dx <- c(diff(tag$lon), NA_real_)
  dy <- c(diff(tag$lat), NA_real_)
  
  dist <- sqrt(dx^2 + dy^2)
  
  # absolute movement angle
  abs.angle <- atan2(dy, dx)
  
  # relative turning angle
  rel.angle <- rep(NA_real_, n)
  
  if (n >= 3) {
    angle.diff <- diff(abs.angle)
    # Wrap angles to [-pi, pi]
    angle.diff <- atan2(
      sin(angle.diff),
      cos(angle.diff)
    )
    rel.angle[2:n] <- angle.diff
  }
  
  # time difference to next observation, in seconds
  dt <- c(
    as.numeric(diff(tag$dTime), units = "secs"),
    NA_real_
  )
  
  data.frame(
    x         = tag$lon,
    y         = tag$lat,
    date      = tag$dTime,
    dx        = dx,
    dy        = dy,
    dist      = dist,
    abs.angle = abs.angle,
    rel.angle = rel.angle,
    dt        = dt
  )
}


# Get global land polygons
get_land <- function() {
  land <- rnaturalearth::ne_countries(
    scale = "medium",
    returnclass = "sf"
  )
  
  land <- st_transform(land, 4326)
  
  # One geometry makes repeated point-in-land tests faster
  land <- st_union(land)
  
  land
}


# Determine whether one lon/lat coordinate is on land
is_on_land <- function(x, y, land) {
  
  pt <- st_sfc(
    st_point(c(x, y)),
    crs = 4326
  )
  
  any(st_intersects(pt, land, sparse = FALSE))
}


############################################################
# CRW simulation
############################################################

createCRW <- function(
    tags,
    tagid,
    n.sim = 100,
    reverse = FALSE,
    out.dir = ".",
    make_plot = FALSE,
    max_attempts = 10000
) {
  
  message("Tag: ", tagid)
  
  dir.create(
    out.dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  ##########################################################
  # Prepare tag data
  ##########################################################
  
  tags <- standardize_lon(tags)
  
  tag <- tags[
    tags$tag == tagid,
    c("lon", "lat", "dTime")
  ]
  
  tag <- tag[order(tag$dTime), ]
  
  
  if (reverse) {
    tag <- tag[nrow(tag):1, ]
  }
  
  
  # Remove duplicate timestamps
  tag <- tag[!duplicated(tag$dTime), ]
  
  
  # Remove missing coordinates/times
  tag <- tag[
    complete.cases(tag[, c("lon", "lat", "dTime")]),
  ]
  
  
  n.tag <- nrow(tag)
  
  if (n.tag < 3) {
    stop("Need at least 3 valid tag locations.")
  }
  
  
  ##########################################################
  # Output filename
  ##########################################################
  
  if (reverse) {
    
    out.csv <- file.path(
      out.dir,
      sprintf("crw_sim_reverse_%s.csv", tagid)
    )
    
  } else {
    
    out.csv <- file.path(
      out.dir,
      sprintf("crw_sim_%s.csv", tagid)
    )
  }
  
  
  ##########################################################
  # Calculate trajectory statistics
  ##########################################################
  
  tr <- calculate_trajectory(tag)
  
  
  # Rows that can actually be sampled
  valid.steps <- which(
    !is.na(tr$dist) &
      !is.na(tr$rel.angle) &
      !is.na(tr$dt)
  )
  
  
  if (length(valid.steps) == 0) {
    stop("No valid movement steps found.")
  }
  
  
  ##########################################################
  # Land geometry
  ##########################################################
  
  land <- get_land()
  
  
  ##########################################################
  # Run simulations
  ##########################################################
  
  simulations <- vector(
    mode = "list",
    length = n.sim
  )
  
  
  for (k in seq_len(n.sim)) {
    
    message(
      "  simulation ",
      k,
      " / ",
      n.sim
    )
    
    
    sim <- data.frame(
      x         = rep(NA_real_, n.tag),
      y         = rep(NA_real_, n.tag),
      t         = as.POSIXct(
        rep(NA_character_, n.tag),
        tz = attr(tag$dTime, "tzone")
      ),
      flag      = NA_real_,
      iteration = k
    )
    
    
    ########################################################
    # Initial position
    ########################################################
    
    sim$x[1] <- tag$lon[1]
    sim$y[1] <- tag$lat[1]
    sim$t[1] <- tag$dTime[1]
    
    
    # Original code uses trajectory row 2 as starting angle
    angle <- tr$abs.angle[2]
    
    if (is.na(angle)) {
      angle <- tr$abs.angle[
        which(!is.na(tr$abs.angle))[1]
      ]
    }
    
    
    ########################################################
    # Build simulated track
    ########################################################
    
    for (j in 2:n.tag) {
      
      valid.location <- FALSE
      attempts <- 0
      
      
      while (!valid.location) {
        
        attempts <- attempts + 1
        
        
        if (attempts > max_attempts) {
          
          stop(
            paste0(
              "Could not find a water location after ",
              max_attempts,
              " attempts at simulation ",
              k,
              ", step ",
              j,
              "."
            )
          )
        }
        
        
        # Random observed movement step
        i <- sample(
          valid.steps,
          size = 1
        )
        
        
        step.dist <- tr$dist[i]
        
        angle <- angle + tr$rel.angle[i]
        
        
        ####################################################
        # New simulated location
        ####################################################
        
        x <- sim$x[j - 1] +
          step.dist * cos(angle)
        
        y <- sim$y[j - 1] +
          step.dist * sin(angle)
        
        
        ####################################################
        # Reject locations on land
        ####################################################
        
        on.land <- is_on_land(
          x,
          y,
          land
        )
        
        
        if (!on.land) {
          
          sim$x[j] <- x
          sim$y[j] <- y
          
          sim$t[j] <-
            sim$t[j - 1] +
            tr$dt[i]
          
          valid.location <- TRUE
        }
      }
    }
    
    
    ########################################################
    # Calculate original pseudo-track quality flag
    ########################################################
    
    tagstart <- tag[c(1, 2, n.tag), ]
    
    tagsim <- sim[c(1, 2, n.tag), ]
    
    
    # Preserve adjustment from original code
    tagstart$lat[2] <-
      tagstart$lat[1] - 0.01
    
    tagsim$y[2] <-
      tagsim$y[1] - 0.01
    
    
    trstart <- calculate_trajectory(
      tagstart
    )
    
    sim.temp <- data.frame(
      lon = tagsim$x,
      lat = tagsim$y,
      dTime = tagsim$t
    )
    
    trsim <- calculate_trajectory(
      sim.temp
    )
    
    
    # Original code used the second movement
    comparison.row <- 2
    
    
    distdiff <- abs(
      trstart$dist[comparison.row] -
        trsim$dist[comparison.row]
    )
    
    
    angdiff <- abs(
      trstart$rel.angle[comparison.row] *
        180 / pi -
        trsim$rel.angle[comparison.row] *
        180 / pi
    )
    
    
    flag <- (
      distdiff /
        trstart$dist[comparison.row] *
        3
    ) +
      angdiff / 45
    
    
    sim$flag <- flag
    
    
    simulations[[k]] <- sim
  }
  
  
  ##########################################################
  # Combine all simulations
  ##########################################################
  
  sim.alltags <- bind_rows(
    simulations
  )
  
  
  ##########################################################
  # Write CSV
  ##########################################################
  
  write.csv(
    sim.alltags,
    out.csv,
    row.names = FALSE
  )
  
  
  ##########################################################
  # Optional output plot
  ##########################################################
  
  if (make_plot) {
    
    out.png <- file.path(
      out.dir,
      sprintf(
        "crw_sim_%s.png",
        tagid
      )
    )
    
    
    png(
      out.png,
      width = 1200,
      height = 1200,
      res = 150
    )
    
    
    plot(
      st_geometry(land),
      xlim = range(
        c(tag$lon, sim.alltags$x),
        na.rm = TRUE
      ),
      ylim = range(
        c(tag$lat, sim.alltags$y),
        na.rm = TRUE
      ),
      axes = TRUE
    )
    
    
    lines(
      tag$lon,
      tag$lat
    )
    
    
    for (k in seq_len(n.sim)) {
      
      this.sim <- sim.alltags[
        sim.alltags$iteration == k,
      ]
      
      lines(
        this.sim$x,
        this.sim$y
      )
    }
    
    
    points(
      tag$lon[1],
      tag$lat[1],
      pch = 19
    )
    
    
    title(
      main = paste(
        "CRW simulations:",
        tagid
      )
    )
    
    
    dev.off()
  }
  
  
  return(sim.alltags)
}



############################################################
# CRW that allows locations on land
#
# This replaces the old create.land.CRW().
#
# NOTE:
# The original function calculated "place = over(...)"
# but then never actually used the result to reject points.
# Therefore this function intentionally does NOT perform
# a land check.
############################################################

create.land.CRW <- function(
    tags,
    tagid,
    n.sim = 100,
    reverse = FALSE,
    out.dir = "."
) {
  
  message("Tag: ", tagid)
  
  dir.create(
    out.dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  tags <- standardize_lon(tags)
  
  tag <- tags[
    tags$id == tagid,
    c("lon", "lat", "dTime")
  ]
  
  tag <- tag[order(tag$dTime), ]
  
  
  if (reverse) {
    tag <- tag[nrow(tag):1, ]
  }
  
  
  tag <- tag[
    !duplicated(tag$dTime),
  ]
  
  tag <- tag[
    complete.cases(tag),
  ]
  
  
  n.tag <- nrow(tag)
  
  if (n.tag < 3) {
    stop("Need at least 3 valid tag locations.")
  }
  
  
  if (reverse) {
    
    out.csv <- file.path(
      out.dir,
      sprintf(
        "crw_sim_reverse_%s.csv",
        tagid
      )
    )
    
  } else {
    
    out.csv <- file.path(
      out.dir,
      sprintf(
        "crw_sim_%s.csv",
        tagid
      )
    )
  }
  
  
  tr <- calculate_trajectory(tag)
  
  
  valid.steps <- which(
    !is.na(tr$dist) &
      !is.na(tr$rel.angle) &
      !is.na(tr$dt)
  )
  
  
  simulations <- vector(
    "list",
    n.sim
  )
  
  
  for (k in seq_len(n.sim)) {
    
    message(
      "  simulation ",
      k,
      " / ",
      n.sim
    )
    
    
    sim <- data.frame(
      x = rep(NA_real_, n.tag),
      y = rep(NA_real_, n.tag),
      t = as.POSIXct(
        rep(NA_character_, n.tag),
        tz = attr(tag$dTime, "tzone")
      ),
      flag = NA_real_,
      iteration = k
    )
    
    
    sim$x[1] <- tag$lon[1]
    sim$y[1] <- tag$lat[1]
    sim$t[1] <- tag$dTime[1]
    
    
    angle <- tr$abs.angle[2]
    
    
    for (j in 2:n.tag) {
      
      i <- sample(
        valid.steps,
        1
      )
      
      
      step.dist <- tr$dist[i]
      
      angle <-
        angle +
        tr$rel.angle[i]
      
      
      sim$x[j] <-
        sim$x[j - 1] +
        step.dist * cos(angle)
      
      sim$y[j] <-
        sim$y[j - 1] +
        step.dist * sin(angle)
      
      
      sim$t[j] <-
        sim$t[j - 1] +
        tr$dt[i]
    }
    
    
    ########################################################
    # Quality flag
    ########################################################
    
    tagstart <- tag[
      c(1, 2, n.tag),
    ]
    
    tagsim <- sim[
      c(1, 2, n.tag),
    ]
    
    
    tagstart$lat[2] <-
      tagstart$lat[1] - 0.01
    
    tagsim$y[2] <-
      tagsim$y[1] - 0.01
    
    
    trstart <- calculate_trajectory(
      tagstart
    )
    
    
    trsim <- calculate_trajectory(
      data.frame(
        lon = tagsim$x,
        lat = tagsim$y,
        dTime = tagsim$t
      )
    )
    
    
    comparison.row <- 2
    
    
    distdiff <- abs(
      trstart$dist[comparison.row] -
        trsim$dist[comparison.row]
    )
    
    
    angdiff <- abs(
      trstart$rel.angle[comparison.row] *
        180 / pi -
        trsim$rel.angle[comparison.row] *
        180 / pi
    )
    
    
    sim$flag <-
      distdiff /
      trstart$dist[comparison.row] *
      3 +
      angdiff / 45
    
    
    simulations[[k]] <- sim
  }
  
  
  sim.alltags <- bind_rows(
    simulations
  )
  
  
  write.csv(
    sim.alltags,
    out.csv,
    row.names = FALSE
  )
  
  
  sim.alltags
}



############################################################
# BUFFER ABSENCE POINTS
#
# Modern replacement for:
#   coordinates()
#   bbox()
#   spDists()
#   spsample()
#
# buffdist is interpreted as KILOMETERS.
#
# NOTE:
# The old code sampled a rectangular bbox around each
# location even though the function was called "buffer".
# This version uses a TRUE circular buffer.
############################################################

createbufferabsence <- function(
    tags,
    tagid,
    n.sim = 100,
    buffdist = 100,
    out.dir = "."
) {
  
  message("Tag: ", tagid)
  
  
  dir.create(
    out.dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  tags <- standardize_lon(tags)
  
  
  tag <- tags[
    tags$id == tagid,
    c("lon", "lat", "dTime")
  ]
  
  
  tag <- tag[
    !duplicated(tag$dTime),
  ]
  
  
  tag <- tag[
    complete.cases(tag),
  ]
  
  
  if (nrow(tag) == 0) {
    stop("No valid locations for tag ", tagid)
  }
  
  
  out.csv <- file.path(
    out.dir,
    sprintf(
      "bufferpts_sim_%s.csv",
      tagid
    )
  )
  
  
  ##########################################################
  # Convert observations to sf
  ##########################################################
  
  tag.sf <- st_as_sf(
    tag,
    coords = c("lon", "lat"),
    crs = 4326,
    remove = FALSE
  )
  
  
  output <- vector(
    "list",
    nrow(tag.sf)
  )
  
  
  for (i in seq_len(nrow(tag.sf))) {
    
    ########################################################
    # Proper geographic buffer
    #
    # Because geometry is EPSG:4326 and s2 is enabled,
    # buffer distance is interpreted in meters.
    ########################################################
    
    buffer <- st_buffer(
      tag.sf[i, ],
      dist = buffdist * 1000
    )
    
    
    ########################################################
    # Random points inside buffer
    ########################################################
    
    pts <- st_sample(
      buffer,
      size = n.sim,
      type = "random"
    )
    
    
    coords <- st_coordinates(
      pts
    )
    
    
    sim <- data.frame(
      lon       = coords[, "X"],
      lat       = coords[, "Y"],
      dTime     = tag$dTime[i],
      step      = i,
      ID        = tagid,
      iteration = seq_len(nrow(coords))
    )
    
    
    output[[i]] <- sim
  }
  
  
  sim.allbufftags <- bind_rows(
    output
  )
  
  
  write.csv(
    sim.allbufftags,
    out.csv,
    row.names = FALSE
  )
  
  
  return(sim.allbufftags)
}



############################################################
# BACKGROUND ABSENCE POINTS
#
# Generates random points throughout the bounding box of
# ALL tag locations, preserving the logic of the old
# studyarea = bbox(tags.sp).
############################################################

createbackgroundabsence <- function(
    tags,
    tagid,
    n.sim = 100,
    out.dir = "."
) {
  
  message("Tag: ", tagid)
  
  
  dir.create(
    out.dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  tags <- standardize_lon(tags)
  
  
  ##########################################################
  # Remove invalid coordinates from overall study area
  ##########################################################
  
  tags.valid <- tags[
    complete.cases(
      tags[, c("lon", "lat")]
    ),
  ]
  
  
  tag <- tags.valid[
    tags.valid$id == tagid,
    c("lon", "lat", "dTime")
  ]
  
  
  tag <- tag[
    !duplicated(tag$dTime),
  ]
  
  
  tag <- tag[
    complete.cases(tag),
  ]
  
  
  if (nrow(tag) == 0) {
    stop("No valid locations for tag ", tagid)
  }
  
  
  out.csv <- file.path(
    out.dir,
    sprintf(
      "backgroundpts_sim_%s.csv",
      tagid
    )
  )
  
  
  ##########################################################
  # Study area = bbox of all observations
  ##########################################################
  
  tags.sf <- st_as_sf(
    tags.valid,
    coords = c("lon", "lat"),
    crs = 4326,
    remove = FALSE
  )
  
  
  studyarea <- st_bbox(
    tags.sf
  ) |>
    st_as_sfc()
  
  
  ##########################################################
  # Generate background points for every observation
  ##########################################################
  
  output <- vector(
    "list",
    nrow(tag)
  )
  
  
  for (i in seq_len(nrow(tag))) {
    
    pts <- st_sample(
      studyarea,
      size = n.sim,
      type = "random"
    )
    
    
    coords <- st_coordinates(
      pts
    )
    
    
    sim <- data.frame(
      lon       = coords[, "X"],
      lat       = coords[, "Y"],
      dTime     = tag$dTime[i],
      step      = i,
      ID        = tagid,
      iteration = seq_len(nrow(coords))
    )
    
    
    output[[i]] <- sim
  }
  
  
  sim.allbacktags <- bind_rows(
    output
  )
  
  
  write.csv(
    sim.allbacktags,
    out.csv,
    row.names = FALSE
  )
  
  
  return(sim.allbacktags)
}



