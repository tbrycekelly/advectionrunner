#' @title Get Velocity (OSCAR)
#' @author Thomas Bryce Kelly
#' @export
get.vel.oscar = function(lon, lat, depth, time, advection) {
  
  grid = data.frame(lon = lon, lat = lat)
  grid$lon[grid$lon < 0] = grid$lon[grid$lon < 0] + 360
  grid$u = 0
  grid$v = 0
  
  if (time < min(advection$time) | time > max(advection$time)) {
    message('Improper advection product loaded for time = ', time)
    nil = rep(0, length(lon))
    
    return(list(u = nil, v = nil, w = nil))
  }
  
  t2 = min(which(advection$time > time))
  t1 = t2-1
  t1w = as.numeric(advection$time[t2] - time) / as.numeric(advection$time[t2] - advection$time[t1])
  
  x2 = sapply(grid$lon, function(x) {min(which(advection$lon > x), length(advection$lon))})
  y2 = sapply(grid$lat, function(x) {max(which(advection$lat > x), 1)})
  
  ## Periodic boundary conditions
  if (abs(diff(range(advection$lon))) > 350) {
    x1 = (x2 - 1) %% length(advection$lon)
  } else {
    x1 = pmax(x2 - 1, 1)
  }
  y1 = pmin(y2 + 1, length(advection$lat))
  
  ## Calculate weights
  x1w = (advection$lon[x2] - grid$lon) / (advection$lon[x2] - advection$lon[x1])
  y1w = (advection$lat[y2] - grid$lat) / (advection$lat[y2] - advection$lat[y1])
  
  ## calculate u
  grid$u = t1w * ((advection$u[cbind(x1,y1,t1)] * x1w + advection$u[cbind(x2,y1,t1)] * (1 - x1w)) * y1w + (advection$u[cbind(x1,y2,t1)] * x1w + advection$u[cbind(x2,y2,t1)] * (1 - x1w)) * (1 - y1w)) +
    (1 - t1w) * ((advection$u[cbind(x1,y1,t2)] * x1w + advection$u[cbind(x2,y1,t2)] * (1 - x1w)) * y1w + (advection$u[cbind(x1,y2,t2)] * x1w + advection$u[cbind(x2,y2,t2)] * (1 - x1w)) * (1 - y1w))
  
  ## calculate v
  grid$v = t1w * ((advection$v[cbind(x1,y1,t1)] * x1w + advection$v[cbind(x2,y1,t1)] * (1 - x1w)) * y1w + (advection$v[cbind(x1,y2,t1)] * x1w + advection$v[cbind(x2,y2,t1)] * (1 - x1w)) * (1 - y1w)) +
    (1 - t1w) * ((advection$v[cbind(x1,y1,t2)] * x1w + advection$v[cbind(x2,y1,t2)] * (1 - x1w)) * y1w + (advection$v[cbind(x1,y2,t2)] * x1w + advection$v[cbind(x2,y2,t2)] * (1 - x1w)) * (1 - y1w))
  
  grid[is.na(grid)] = 0
  
  ## Return
  list(u = grid$u,
       v = grid$v,
       w = rep(0, length(lon)))
}


#' @title Get Velocity (OSCAR)
#' @author Thomas Bryce Kelly
#' @export
get.vel.globcurrent = function(lon, lat, depth, time, advection) {
  
  grid = data.frame(lon = lon, lat = lat)
  grid$lon[grid$lon < 0] = grid$lon[grid$lon < 0] + 360
  grid$u = 0
  grid$v = 0
  
  if (time < min(advection$time) | time > max(advection$time)) {
    message('Improper advection product loaded for time = ', time)
    nil = rep(0, length(lon))
    
    return(list(u = nil, v = nil, w = nil))
  }
  
  t2 = min(which(advection$time > time))
  t1 = t2-1
  t1w = as.numeric(advection$time[t2] - time) / as.numeric(advection$time[t2] - advection$time[t1])
  
  x2 = sapply(grid$lon, function(x) {min(which(advection$lon > x), length(advection$lon))})
  y2 = sapply(grid$lat, function(x) {min(which(advection$lat > x), length(advection$lat))})
  
  ## Periodic boundary conditions
  if (abs(diff(range(advection$lon))) > 350) {
    x1 = (x2 - 1) %% length(advection$lon)
  } else {
    x1 = pmax(x2 - 1, 1)
  }
  y1 = pmax(y2 - 1, 1)
  
  ## Calculate weights
  x1w = (advection$lon[x2] - grid$lon) / (advection$lon[x2] - advection$lon[x1])
  y1w = (advection$lat[y2] - grid$lat) / (advection$lat[y2] - advection$lat[y1])
  
  ## calculate u
  grid$u = t1w * ((advection$u[cbind(x1,y1,t1)] * x1w + advection$u[cbind(x2,y1,t1)] * (1 - x1w)) * y1w + (advection$u[cbind(x1,y2,t1)] * x1w + advection$u[cbind(x2,y2,t1)] * (1 - x1w)) * (1 - y1w)) +
    (1 - t1w) * ((advection$u[cbind(x1,y1,t2)] * x1w + advection$u[cbind(x2,y1,t2)] * (1 - x1w)) * y1w + (advection$u[cbind(x1,y2,t2)] * x1w + advection$u[cbind(x2,y2,t2)] * (1 - x1w)) * (1 - y1w))
  
  ## calculate v
  grid$v = t1w * ((advection$v[cbind(x1,y1,t1)] * x1w + advection$v[cbind(x2,y1,t1)] * (1 - x1w)) * y1w + (advection$v[cbind(x1,y2,t1)] * x1w + advection$v[cbind(x2,y2,t1)] * (1 - x1w)) * (1 - y1w)) +
    (1 - t1w) * ((advection$v[cbind(x1,y1,t2)] * x1w + advection$v[cbind(x2,y1,t2)] * (1 - x1w)) * y1w + (advection$v[cbind(x1,y2,t2)] * x1w + advection$v[cbind(x2,y2,t2)] * (1 - x1w)) * (1 - y1w))
  
  grid[is.na(grid)] = 0
  
  ## Return
  list(u = grid$u,
       v = grid$v,
       w = rep(0, length(lon)))
}


#' @title Get Velocity (CMEMS)
#' @author Thomas Bryce Kelly
#' @export
get.vel.cmems = function(lon, lat, depth, time, advection) {
  
  grid = data.frame(lon = lon, lat = lat, depth = depth)
  grid$lon[grid$lon < 0] = grid$lon[grid$lon < 0] + 360
  grid$u = NA
  grid$v = NA
  grid$w = NA
  
  ## check for timing conflict
  if (time < min(advection$time) | time > max(advection$time)) {
    message('Improper advection product loaded for time = ', time)
    nil = rep(0, length(lon))
    
    return(list(u = nil, v = nil, w = nil))
  }
  
  t2 = min(which(advection$time > time))
  t1 = t2-1
  t1w = as.numeric(advection$time[t2] - time) / as.numeric(advection$time[t2] - advection$time[t1])
  
  for (i in 1:nrow(grid)) {
    ## Find Indicies
    x2 = min(which(advection$lon > grid$lon[i]))
    x1 = x2 - 1                         ## Makes assumptions about no boundaries
    y2 = max(which(advection$lat > grid$lat[i]))
    y1 = y2 + 1
    z2 = min(which(advection$z < grid$depth[i]))
    z1 = z2 - 1
    
    if (x1 == 0 | y2 == 0 | t1 == 0 | z1 == 0 | x2 > length(advection$lon) | y1 > length(advection$lat) | z2 > length(advection$z) | t2 > length(advection$time)){
      message('Point out of bounds! x1 = ', x1, ', y1 = ', y1, ', t1 = ', t1)
      grid$u[i] = 0
      grid$v[i] = 0
      grid$w[i] = 0
    } else {
      
      ## Calculate weights
      x1w = (advection$lon[x2] - grid$lon[i]) / (advection$lon[x2] - advection$lon[x1])
      y1w = (advection$lat[y2] - grid$lat[i]) / (advection$lat[y2] - advection$lat[y1])
      z1w = (advection$z[z2] - grid$depth[i]) / (advection$z[z2] - advection$z[z1])
      
      ## calculate u
      u1 = z1w * ((advection$u[x1,y1,z1,t1] * x1w + advection$u[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$u[x1,y2,z1,t1] * x1w + advection$u[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) +
        (1 - z1w) * ((advection$u[x1,y1,z2,t1] * x1w + advection$u[x2,y1,z2,t1] * (1 - x1w)) * y1w + (advection$u[x1,y2,z2,t1] * x1w + advection$u[x2,y2,z2,t1] * (1 - x1w)) * (1 - y1w))
      u2 = z1w * ((advection$u[x1,y1,z1,t2] * x1w + advection$u[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$u[x1,y2,z1,t2] * x1w + advection$u[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) +
        (1 - z1w) * ((advection$u[x1,y1,z1,t2] * x1w + advection$u[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$u[x1,y2,z1,t2] * x1w + advection$u[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w))
      grid$u[i] = u1 * t1w + u2 * (1 - t1w)
      
      ## calculate v
      v1 = z1w * ((advection$v[x1,y1,z1,t1] * x1w + advection$v[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t1] * x1w + advection$v[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) +
        (1 - z1w) * ((advection$v[x1,y1,z2,t1] * x1w + advection$v[x2,y1,z2,t1] * (1 - x1w)) * y1w + (advection$v[x1,y2,z2,t1] * x1w + advection$v[x2,y2,z2,t1] * (1 - x1w)) * (1 - y1w))
      v2 = z1w * ((advection$v[x1,y1,z1,t2] * x1w + advection$v[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t2] * x1w + advection$v[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) +
        (1 - z1w) * ((advection$v[x1,y1,z1,t2] * x1w + advection$v[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t2] * x1w + advection$v[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w))
      grid$v[i] = v1 * t1w + v2 * (1 - t1w)
      
      ## calculate w
      w1 = z1w * ((advection$w[x1,y1,z1,t1] * x1w + advection$w[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t1] * x1w + advection$w[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) +
        (1 - z1w) * ((advection$w[x1,y1,z2,t1] * x1w + advection$w[x2,y1,z2,t1] * (1 - x1w)) * y1w + (advection$w[x1,y2,z2,t1] * x1w + advection$w[x2,y2,z2,t1] * (1 - x1w)) * (1 - y1w))
      w2 = z1w * ((advection$w[x1,y1,z1,t2] * x1w + advection$w[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t2] * x1w + advection$w[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) +
        (1 - z1w) * ((advection$w[x1,y1,z1,t2] * x1w + advection$w[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t2] * x1w + advection$w[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w))
      grid$w[i] = w1 * t1w + w2 * (1 - t1w)
    }
  }
  
  grid[is.na(grid)] = 0
  
  ## Return
  list(u = grid$u,
       v = grid$v,
       w = grid$w)
}


#' @title Get Velocity (ROMS)
#' @author Thomas Bryce Kelly
#' @export
get.vel.roms = function(lon, lat, depth, time, advection) {
  
  ## Build return object
  velocity = data.frame(lon = lon, lat = lat, depth = depth, time = time, u = NA, v = NA, w = NA)
  velocity$lon = velocity$lon %% 360
  
  if (time < min(advection$time)) {
    warning(paste0('Improper advection product loaded for time = ', time, ' (too early)'))
    t2 = 1
    t1 = 1
    t1w = 0.5
  } else if (time > max(advection$time)) {
    warning(paste0('Improper advection product loaded for time = ', time, ' (too early)'))
    t2 = length(roms$time)
    t1 = length(roms$time)
    t1w = 0.5
  } else {
    ## Time weights: linear in time
    t2 = min(which(advection$time > time))
    t1 = t2-1
    t1w = as.numeric(advection$time[t2] - time) / as.numeric(advection$time[t2] - advection$time[t1])
  }
  
  for (i in 1:nrow(velocity)) {
    index = which.min((velocity$lon[i] - advection$lon)^2 + (velocity$lat[i] - advection$lat)^2)
    xx = index %% dim(advection$lon)[1]
    if (xx == 0) { xx = dim(advection$lon)[1] }
    yy = floor((index - 1) / dim(advection$lon)[1]) + 1
    
    
    if (advection$lon[xx, yy] > velocity$lon[i]) { x1 = max(1, xx-1); x2 = xx } else { x1 = xx; x2 = min(xx + 1, dim(advection$lon)[1])}
    if (advection$lat[xx, yy] > velocity$lat[i]) { y1 = max(1, yy-1); y2 = yy } else { y1 = yy; y2 = min(yy + 1, dim(advection$lon)[2])}
    
    
    depths = apply(roms$z[c(x1, x2), c(y1,y2),], 3, function(x){ mean(x[!is.na(x)])})
    z2 = max(which(depths < velocity$depth[i]))
    z1 = min(z2 + 1, dim(roms$u)[3])
    
    if (x1 == 0 | y2 == 0 | x2 > dim(advection$lon)[1] | y1 > dim(advection$lat)[2]){
      message('Point out of bounds! x1 = ', x1, ', y1 = ', y1, ', z1 = ', z1, ', t1 = ', t1)
      grid$u[i] = 0
      grid$v[i] = 0
      grid$w[i] = 0
    } else {
      
      ## Calculate weights
      x1w = (advection$lon[x2,y1] - velocity$lon[i]) / (advection$lon[x2,y1] - advection$lon[x1,y1])
      y1w = (advection$lat[x1,y2] - velocity$lat[i]) / (advection$lat[x1,y2] - advection$lat[x1,y1])
      z1w = (depths[z2] - velocity$depth[i]) / (depths[z2] - depths[z1])
      
      ## calculate u
      u1 = ((advection$u[x1,y1,z1,t1] * x1w + advection$u[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$u[x1,y2,z1,t1] * x1w + advection$u[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) * z1w +
        ((advection$u[x1,y1,z1,t1] * x1w + advection$u[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$u[x1,y2,z1,t1] * x1w + advection$u[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) * (1 - z1w)
      u2 = ((advection$u[x1,y1,z2,t2] * x1w + advection$u[x2,y1,z2,t2] * (1 - x1w)) * y1w + (advection$u[x1,y2,z2,t2] * x1w + advection$u[x2,y2,z2,t2] * (1 - x1w)) * (1 - y1w)) * z1w +
        ((advection$u[x1,y1,z2,t2] * x1w + advection$u[x2,y1,z2,t2] * (1 - x1w)) * y1w + (advection$u[x1,y2,z2,t2] * x1w + advection$u[x2,y2,z2,t2] * (1 - x1w)) * (1 - y1w)) * (1 - z1w)
      velocity$u[i] = u1 * t1w + u2 * (1 - t1w)
      
      ## calculate v
      v1 = ((advection$v[x1,y1,z1,t1] * x1w + advection$v[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t1] * x1w + advection$v[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) * z1w +
        ((advection$v[x1,y1,z1,t1] * x1w + advection$v[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t1] * x1w + advection$v[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) * (1 - z1w)
      v2 = ((advection$v[x1,y1,z1,t2] * x1w + advection$v[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t2] * x1w + advection$v[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) * z1w +
        ((advection$v[x1,y1,z1,t2] * x1w + advection$v[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$v[x1,y2,z1,t2] * x1w + advection$v[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) * (1 - z1w)
      velocity$v[i] = v1 * t1w + v2 * (1 - t1w)
      
      ## calculate w
      w1 = ((advection$w[x1,y1,z1,t1] * x1w + advection$w[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t1] * x1w + advection$w[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) * z1w +
        ((advection$w[x1,y1,z1,t1] * x1w + advection$w[x2,y1,z1,t1] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t1] * x1w + advection$w[x2,y2,z1,t1] * (1 - x1w)) * (1 - y1w)) * (1 - z1w)
      w2 = ((advection$w[x1,y1,z1,t2] * x1w + advection$w[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t2] * x1w + advection$w[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) * z1w +
        ((advection$w[x1,y1,z1,t2] * x1w + advection$w[x2,y1,z1,t2] * (1 - x1w)) * y1w + (advection$w[x1,y2,z1,t2] * x1w + advection$w[x2,y2,z1,t2] * (1 - x1w)) * (1 - y1w)) * (1 - z1w)
      velocity$w[i] = w1 * t1w + w2 * (1 - t1w)
    }
  }
  velocity[is.na(velocity)] = 0
  
  ## Return
  list(u = velocity$u, v = velocity$v, w = velocity$w)
}

