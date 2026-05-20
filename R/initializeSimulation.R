
#' @title Initialize Lagrangian Model
#' @param t.start start time for the Lagrangian model (POSIX)
#' @param t.end end time for the Lagrangian model (POSIX)
#' @param t.step time between internal model steps (sec)
#' @param save.freq number of time steps between particle saves
#' @param nparticles maximum number of particles considered
#' @param verbose output flag for setup data
#' @author Thomas Bryce Kelly
#' @export
initializeSimulation = function(t.start,
                                 t.end,
                                 t.step,
                                 save.freq,
                                 nparticles,
                                 verbose = T) {
  if (verbose) {message(Sys.time(), ': Setting up Lagrangian model meta parameters (e.g. timestepping values, number of save points, etc)')}
  
  meta = list(t.start = t.start,
              t.end = t.end,
              t.step = t.step,
              nstep = abs(floor(as.numeric(difftime(t.end, t.start, units = 'sec')) / t.step)),
              save.freq = save.freq,
              nsave = abs(ceiling(as.numeric(ceiling(difftime(t.end, t.start, units = 'sec')) / t.step) / save.freq)) + 1,
              nparticles = nparticles,
              params = c('lon', 'lat', 'depth', 'u', 'v', 'w', 'T', 'S', 'Alive'))
  
  hist = initializeHistory(meta, verbose = verbose)
  
  list(meta = meta, hist = hist)
}

