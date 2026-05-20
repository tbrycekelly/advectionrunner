
#' @title Initiate Lagrangian Particles
#' @author Thomas Bryce Kelly
#' @param lon Longitude values of the lagrangian floats
#' @param lat Latitude values of the lagrangian floats
#' @param depth Depths of the lagrangian floats
#' @param time POSIX datetime of lagrangian floats
#' @param sink Sinking velocity (m s-1) of the lagrangian float
#' @param const.depth Depth (m) at which to maintain regardless of vertical velocity
#' @param density Density (kg m-3) of the float in order to maintain isopycnal position
#' @param verbose Verbose flag, default = T
#' @export
inititializeParticles = function(lon = NA,
                                     lat = NA,
                                     depth = NA,
                                     time = NA,
                                     sink = NA,
                                     const.depth = NA,
                                     density = NA,
                                     verbose = T) {
  
  if (verbose) {
    message('Initializing Langraign Particle Data Structure...')
    message('This function is helpful in organizing the initial data structure in order to be compatible for the advection scripts in this library. Optionally you can provide vectors (one entry per particle).')
    message('Optional Entries:')
    message(' sink:\t\t the sinking speed of the particle (m/s).')
    message(' const.depth:\t a depth for the particle to remain at (m)')
    message(' density:\t an isopycnal density for the float to stay at (kg m-3) -- Not yet implemented!')
    message('Note:\t\t Longitudes will be coerced to 0-360 for compatibility.\n')
  }
  
  a = data.frame(ID = c(1:length(lon)), lon = lon, lat = lat, depth = depth, start.time = time, sink = sink, const.depth = const.depth, density = density,
                 current.lon = lon, current.lat = lat, current.depth = depth, current.u = 0, current.v = 0, current.w = 0, alive = F)
  
  if (verbose){message('\nReturning particle file with ', nrow(a), ' particles.')}
  ## Return
  a
}
