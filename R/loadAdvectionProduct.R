
#' @title Load Advection (MITgcm)
#' @author Thomas Bryce Kelly
#' @description A function used to load an mitgcm file set (offline data fields) and structure in a manner suitable for Lagrangian particle release.
load.advection.mitgcm = function(u.file, v.file, w.file = NULL) {
  
  ## U
  finfo = file.info(u.file)
  uin = file(u.file, 'rb')
  U = readbin(uin, double(), size = 4, n = finfo$size, endian = 'big')
  close(uin)
  
  ## V
  finfo = file.info(v.file)
  vin = file(v.file, 'rb')
  V = readbin(vin, double(), size = 4, n = finfo$size, endian = 'big')
  close(vin)
  
  ## W
  if (!is.null(w.file)) {
    finfo = file.info(w.file)
    win = file(w.file, 'rb')
    W = readbin(uwin, double(), size = 4, n = finfo$size, endian = 'big')
    close(win)
  } else {
    W = 0
  }
  
  ## TODO Add Lon, LAt, TIME, grid, DEPTH, etc
  list(u = U, v = V, w = W)
}



#' @title Load Advection (OSCAR)
#' @author Thomas Bryce Kelly
#' @param file OSCAR file (includign path) to read in
#' @param lats The latitude limits of the resulting model domain
#' @param lons The longitude of the resulting model domain
#' @param verbose A verbose flag
#' @description A function used to load an OSCAR circulation netcdf file and structure in a manner suitable for Lagrangian particle release.
#' @export
load.advection.oscar = function(file, lats = NULL, lons = NULL, get.vel = get.vel.oscar, verbose = F) {
  
  if (verbose) {
    message('Loading OSCAR Advection Product\n Loading OSCAR input file ', file, ' (', format(file.size(file)/2^20, digits = 3), ' MB)... ', appendLF = F)
    a = Sys.time()
  }
  
  f = ncdf4::nc_open(file)
  oscar = f
  u = ncdf4::ncvar_get(f, 'u')
  v = ncdf4::ncvar_get(f, 'v')
  ncdf4::nc_close(f)
  if (verbose) {message('Done.')}
  
  ## Set names
  times = as.POSIXct(oscar$var$u$dim[[4]]$vals * 86400, origin = '1992-10-05 00:00:00', tz = 'GMT')
  dimnames(u) = list(longitude = oscar$var$u$dim[[1]]$vals, latitude = oscar$var$u$dim[[2]]$vals, time = times)
  dimnames(v) = list(longitude = oscar$var$u$dim[[1]]$vals, latitude = oscar$var$u$dim[[2]]$vals, time = times)
  
  oscar = list(u = u, v = v, lon = oscar$var$u$dim[[1]]$vals, lat = oscar$var$u$dim[[2]]$vals, time = times,
               grid = expand.grid(lon = oscar$var$u$dim[[1]]$vals, lat = oscar$var$u$dim[[2]]$vals))
  
  if (!is.null(lats)) {
    l = which(oscar$lat >= lats[1] & oscar$lat <= lats[2])
    oscar$u = oscar$u[,l,]
    oscar$v = oscar$v[,l,]
    oscar$lat = oscar$lat[l]
    oscar$grid = expand.grid(lon = oscar$lon, lat = oscar$lat)
    if (verbose) {message(' Trimming OSCAR latitudes (', length(l), ' entries remain).')}
  }
  if (!is.null(lons)) {
    lons[lons<0] = lons[lons<0] + 360
    ## Filter
    l = which(oscar$lon >= lons[1] & oscar$lon <= lons[2])
    oscar$u = oscar$u[l,,]
    oscar$v = oscar$v[l,,]
    oscar$lon = oscar$lon[l]
    oscar$grid = expand.grid(lon = oscar$lon, lat = oscar$lat)
    if (verbose) {message(' Trimming OSCAR longitudes (', length(l), ' entries remain).')}
  }
  if (verbose){message(' OSCAR succesfully loaded (', format(Sys.time() - a, digits = 3), ' sec).')}
  
  oscar$w = matrix(0, nrow = nrow(oscar$u), ncol = ncol(oscar$u))
  oscar$get.vel = get.vel
  ## Return
  oscar
}




#' @title Load Advection (globcurrent)
#' @author Thomas Bryce Kelly
#' @param file globcurrent file (includign path) to read in
#' @param lats The latitude limits of the resulting model domain
#' @param lons The longitude of the resulting model domain
#' @param verbose A verbose flag
#' @description A function used to load an OSCAR circulation netcdf file and structure in a manner suitable for Lagrangian particle release.
#' @export
load.advection.globcurrent = function(file, lats = NULL, lons = NULL, get.vel = get.vel.globcurrent, verbose = F) {
  
  if (verbose) {
    message('Loading GLOBCurrent Advection Product\n Loading input file ', file, ' (', format(file.size(file)/2^20, digits = 3), ' MB)... ', appendLF = F)
    a = Sys.time()
  }
  
  f = ncdf4::nc_open(file)
  oscar = f
  u = ncdf4::ncvar_get(f, 'eastward_eulerian_current_velocity')
  v = ncdf4::ncvar_get(f, 'northward_eulerian_current_velocity')
  times = ncdf4::ncvar_get(f, 'time')
  ncdf4::nc_close(f)
  if (verbose) {message('Done.')}
  
  ## Set names
  times = as.POSIXct(gsub('Z', '', gsub('T', ' ', times)), tz = 'UTC')
  dimnames(u) = list(longitude = oscar$var$eastward_eulerian_current_velocity$dim[[1]]$vals, latitude = oscar$var$eastward_eulerian_current_velocity$dim[[2]]$vals, time = times)
  dimnames(v) = list(longitude = oscar$var$northward_eulerian_current_velocity$dim[[1]]$vals, latitude = oscar$var$northward_eulerian_current_velocity$dim[[2]]$vals, time = times)
  
  oscar = list(u = u,
               v = v,
               lon = oscar$var$eastward_eulerian_current_velocity$dim[[1]]$vals,
               lat = oscar$var$eastward_eulerian_current_velocity$dim[[2]]$vals,
               time = times,
               grid = expand.grid(lon = oscar$var$eastward_eulerian_current_velocity$dim[[1]]$vals,
                                  lat = oscar$var$eastward_eulerian_current_velocity$dim[[2]]$vals))
  
  if (!is.null(lats)) {
    l = which(oscar$lat >= lats[1] & oscar$lat <= lats[2])
    oscar$u = oscar$u[,l,]
    oscar$v = oscar$v[,l,]
    oscar$lat = oscar$lat[l]
    oscar$grid = expand.grid(lon = oscar$lon, lat = oscar$lat)
    if (verbose) {message(' Trimming GLOBCurrent latitudes (', length(l), ' entries remain).')}
  }
  if (!is.null(lons)) {
    lons[lons<0] = lons[lons<0] + 360
    ## Filter
    l = which(oscar$lon >= lons[1] & oscar$lon <= lons[2])
    oscar$u = oscar$u[l,,]
    oscar$v = oscar$v[l,,]
    oscar$lon = oscar$lon[l]
    oscar$grid = expand.grid(lon = oscar$lon, lat = oscar$lat)
    if (verbose) {message(' Trimming GLOBCurrent longitudes (', length(l), ' entries remain).')}
  }
  if (verbose){message(' GLOBCurrent succesfully loaded (', format(Sys.time() - a, digits = 3), ' sec).')}
  
  oscar$w = matrix(0, nrow = nrow(oscar$u), ncol = ncol(oscar$u))
  oscar$get.vel = get.vel
  
  ## Return
  oscar
}




#' @title Load in ROMS Advection
#' @param path ROMS file (includign path) to read in
#' @param verbose A verbose flag
#' @export
#' @author Thomas Bryce Kelly
#' @import ncdf4
load.advection.roms = function(path, lats = NULL, lons = NULL, get.vel = get.vel.roms, verbose = T) {
  
  if (verbose) {
    message('Loading ROMS Advection Product\n Loading ROMS input file ', path, ' (', format(file.size(path)/2^20, digits = 3), ' MB)... ', appendLF = F)
    a = Sys.time()
  }
  
  file = ncdf4::nc_open(path, write = FALSE)
  
  #### Load variables
  ## Vertical Grid
  h = ncdf4::ncvar_get(file, 'h')
  hc = ncdf4::ncvar_get(file, 'hc')
  theta = ncdf4::ncvar_get(file, 'theta_s')
  N = 42 # Hard coded
  
  h = (h[2:dim(h)[1],] + h[1:(dim(h)[1] - 1),]) / 2 ## interpolate to center of each grid cell
  h = (h[,2:dim(h)[2]] + h[,1:(dim(h)[2] - 1)]) / 2
  
  ## Horizontal
  lat = ncdf4::ncvar_get(file, 'lat_psi')
  lon = ncdf4::ncvar_get(file, 'lon_psi') %% 360
  
  ## Advect
  u = ncdf4::ncvar_get(file, 'u')
  u = (u[,2:dim(u)[2],,] + u[,1:(dim(u)[2] - 1),,]) / 2
  
  v = ncdf4::ncvar_get(file, 'v')
  v = (v[2:dim(v)[1],,,] + v[1:(dim(v)[1] - 1),,,]) / 2
  
  w = ncdf4::ncvar_get(file, 'w')
  w = (w[,,2:dim(w)[3],] + w[,,1:(dim(w)[3] - 1),]) / 2 # depth averaged w
  w = (w[2:dim(w)[1],,,] + w[1:(dim(w)[1] - 1),,,]) / 2
  w = (w[,2:dim(w)[2],,] + w[,1:(dim(w)[2] - 1),,]) / 2
  
  ncdf4::nc_close(file)
  
  dims = c(dim(u)[1], dim(u)[2], dim(u)[3], dim(u)[4])
  dim(u) = dims
  dim(v) = dims
  dim(w) = dims
  
  ## Filter domain
  if (!is.null(lons)) {
    lons = lons %% 360
    l = which(lon[,1] >= lons[1] & lon[,1] <= lons[2]) # TODO Improve lat lon filtering for curvilinear grids!
    u = u[l,,,]
    v = v[l,,,]
    w = w[l,,,]
    lon = lon[l,]
    h = h[l,]
  }
  
  if (!is.null(lats)) {
    l = which(lat[1,] >= lats[1] & lat[1,] <= lats[2])
    u = u[,l,,]
    v = v[,l,,]
    w = w[,l,,]
    lat = lat[l,]
    h = h[,l]
  }
  
  #### Calculated
  grid = expand.grid(lon = lon, lat = lat)
  z = get.zlevel.roms(h, hc, theta, N = N)
  time = get.roms.time(path, TRUE)
  
  if (verbose){message(' ROMS succesfully loaded (', format(Sys.time() - a, digits = 3), ' sec).')}
  
  #### Return object
  list(lat = lat, lon = lon, grid = grid, h = h, z = z, u = u, v = v, w = w, time = time, get.vel = get.vel)
}


#' @title Load in CMEMS Advection
#' @param path CMEMS NC file (includign path) to read in
#' @param verbose A verbose flag
#' @export
#' @author Thomas Bryce Kelly
#' @import ncdf4
load.advection.cmems = function(path, lats = NULL, lons = NULL, get.vel = get.vel.cmems, verbose = T) {
  if (verbose) {message('Loading CMEMS Advection Product.', appendLF = F)}
  a = Sys.time()
  for (i in 1:length(path)) {
    if (verbose) {
      message('\n Loading CMEMS input file ', path[i], ' (', format(file.size(path[i])/2^20, digits = 3), ' MB): ', appendLF = F)
    }
    
    file = ncdf4::nc_open(path[i], write = FALSE)
    
    #### Load variables
    ## Vertical Grid
    z = ncdf4::ncvar_get(file, 'depth')
    #ssh = ncdf4::ncvar_get(file, 'zos')
    ssh = 'not implemented yet'
    
    ## Horizontal
    lat = ncdf4::ncvar_get(file, 'latitude')
    lon = ncdf4::ncvar_get(file, 'longitude') %% 360
    if (verbose) {message(' Grid.', appendLF = F)}
    
    ## Temporal
    time = ncdf4::ncvar_get(file, 'time')
    time = make.time(1950, 1, 1) + time * 3600 ## hours since 1950-01-01
    
    ## Advect
    if (verbose) {message(' U.', appendLF = F)}
    u = ncdf4::ncvar_get(file, 'uo')
    u = array(u, dim = c(length(lon), length(lat), length(z), length(time)))
    if (verbose) {message(' V.', appendLF = F)}
    v = ncdf4::ncvar_get(file, 'vo')
    v = array(v, dim = c(length(lon), length(lat), length(z), length(time)))
    
    ncdf4::nc_close(file)
    
    ## Filter domain
    if (!is.null(lons)) {
      if (verbose) {message(' Filtering Lon.', appendLF = F)}
      lons = lons %% 360
      l = which(lon >= lons[1] & lon <= lons[2]) # TODO Improve lat lon filtering for curvilinear grids!
      u = array(u[l,,,], dim = c(length(l), length(lat), length(z), length(time)))
      v = array(v[l,,,], dim = c(length(l), length(lat), length(z), length(time)))
      lon = lon[l]
      #ssh = array(ssh[l,,,], dim = c(length(l), length(lat), length(time), 1))
    }
    
    if (!is.null(lats)) {
      if (verbose) {message(' Filtering Lat.', appendLF = F)}
      l = which(lat >= lats[1] & lat <= lats[2])
      u = array(u[,l,,], dim = c(length(lon), length(l), length(z), length(time)))
      v = array(v[,l,,], dim = c(length(lon), length(l), length(z), length(time)))
      lat = lat[l]
      #ssh = array(ssh[,l,,], dim = c(length(lon), length(l), length(time), 1))
    }
    
    if (i == 1) {
      cmems = list(lat = lat, lon = lon, z = -z, ssh = ssh, u = u, v = v, w = array(0, dim = c(length(lon), length(lat), length(z), length(time))),
                   time = time) ## negate depth to be consistent with other products
    } else {
      dims = dim(cmems$u)
      cmems$u = array(c(cmems$u, u), dim = c(dims[1:3], dims[4]+1))
      cmems$v = array(c(cmems$u, u), dim = c(dims[1:3], dims[4]+1))
      cmems$time = c(cmems$time, time)
    }
  }
  if (verbose){message('\nCMEMS succesfully loaded (', format(Sys.time() - a, digits = 3), ', ', format(object.size(cmems) / 2^20, digits = 3), ' MB).')}
  #### Return object
  cmems$get.vel = get.vel
  cmems
}



#' @title Load in CMEMS Advection
#' @param path CMEMS NC file (includign path) to read in
#' @param verbose A verbose flag
#' @export
#' @author Thomas Bryce Kelly
#' @import ncdf4
load.advection.ecco = function(u.path, v.path, w.path, lats = NULL, lons = NULL, get.vel = NULL, verbose = T) {
  if (verbose) {message('Loading ECCO Advection Product.', appendLF = F)}
  a = Sys.time()
  
  if (verbose) {
    message('\n Loading ECCO input file ', u.path, ' (', format(file.size(u.path)/2^20, digits = 3), ' MB): ', appendLF = F)
    message('\n Loading ECCO input file ', v.path, ' (', format(file.size(v.path)/2^20, digits = 3), ' MB): ', appendLF = F)
    message('\n Loading ECCO input file ', w.path, ' (', format(file.size(w.path)/2^20, digits = 3), ' MB): ', appendLF = F)
  }
  
  u.file = ncdf4::nc_open(u.path, write = FALSE)
  v.file = ncdf4::nc_open(v.path, write = FALSE)
  w.file = ncdf4::nc_open(w.path, write = FALSE)
  
  #### Load variables
  ## Vertical Grid
  u = ncdf4::ncvar_get(u.file, 'UVEL')
  v = ncdf4::ncvar_get(v.file, 'VVEL')
  w = ncdf4::ncvar_get(w.file, 'WVEL')
  
  ## Domain info
  time = ncdf4::ncvar_get(u.file, 'TIME')* 86400 + make.time(1992, 1, 1)
  lat = ncdf4::ncvar_get(u.file, 'LATITUDE_T')
  lon = ncdf4::ncvar_get(u.file, 'LONGITUDE_T')
  depth = ncdf4::ncvar_get(u.file, 'DEPTH_T')
  
  ## Close files
  ncdf4::nc_close(u.file)
  ncdf4::nc_close(v.file)
  ncdf4::nc_close(w.file)
  
  ## Filter domain
  if (!is.null(lons)) {
    if (verbose) {message(' Filtering Lon.', appendLF = F)}
    lons = lons %% 360
    l = which(lon >= lons[1] & lon <= lons[2]) # TODO Improve lat lon filtering for curvilinear grids!
    u = u[l,,]
    v = v[l,,]
    w = w[l,,]
  }
  
  if (!is.null(lats)) {
    if (verbose) {message(' Filtering Lat.', appendLF = F)}
    l = which(lat >= lats[1] & lat <= lats[2])
    u = u[,l,]
    v = v[,l,]
    w = w[,l,]
  }
  
  #### Calculated
  #grid = expand.grid(lon = lon, lat = lat)
  
  ecco = list(lat = lat, lon = lon, z = depth,
              u = u, v = v, w = w, time = time) ## negate depth to be consistent with other products
  
  if (verbose){message('\nECCO succesfully loaded (', format(Sys.time() - a, digits = 3), ', ', format(object.size(ecco) / 2^20, digits = 3), ' MB).')}
  #### Return object
  ecco$get.vel = get.vel
  ecco
}

