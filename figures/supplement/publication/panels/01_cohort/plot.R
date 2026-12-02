# 01_cohort: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    v <- c(nrow(cohort),sum(is.finite(cohort$bio3)),sum(cohort$pilot_status=="pilot_included"))
    statbar(v,c("GT-qualified","Climate matched","Common analysis"),"Individuals"); ttl("Cohort eligibility")
  }
