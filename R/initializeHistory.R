
#' @title Initialize Lagrangian History
#' @param meta list object containing lagrangian model setup (see init.lagrangian.model())
#' @author Thomas Bryce Kelly
inititializeHistory = function(meta,
                                   extra.tracers = NULL,
                                   verbose = T) {
  ## 1) lon, 2) lat, 3) depth, 4) u, 5) v, 6) w, 7) T, 8) S, 9) Alive
  hist = array(NA, dim = c(meta$nparticles, meta$nsave, 9), dimnames = list(x = c(1:meta$nparticles),
                                                                            y = c(1:meta$nsave),
                                                                            z = c('lon', 'lat', 'depth', 'u', 'v', 'w', 'T', 'S', 'Alive')))
  
  if (!is.null(extra.tracers)) {
    if (class(extra.tracers) == 'data.frame') { ## Incomplete
      for (i in names(extra.tracers)) {
        hist[[i]] = NA
      }
    } else {
      for (i in extra.tracers) {
        hist[[i]] = NA
      }
    }
  }
  if (verbose) {
    message(Sys.time(), ': Initializing Lagrangian history file with z array indexes:\n 1) lon,\n 2) lat,\n 3) depth,\n 4) u,\n 5) v,\n 6) w,\n 7) T,\n 8) S,\n 9) Alive')
    message('Current history file has x = ', meta$nparticles, ' particles and y = ', meta$nsave, ' snapshots.')
  }
  hist
}

