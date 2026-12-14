# Figures drawn in the tests go to a null device, closed when the test ends.
local_null_device <- function(env = parent.frame()) {
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device), envir = env)
}
