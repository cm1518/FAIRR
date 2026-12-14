# Method names are shared by local validation and the CRC comparison.
methods_us <- c("baseline","ellipse","coupled","local","windows","transport","tempered","full")
options_us <- function(method) {
  stopifnot(method %in% methods_us)
  list(elliptical=!(method %in% c("baseline","coupled")),
       coupled=!(method %in% c("baseline","ellipse")),
       joint_shock=method %in% c("windows","full"),
       transport_update=method %in% c("transport","full"),
       tempered=method %in% c("tempered","full"))
}
