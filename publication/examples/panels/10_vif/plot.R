# 10_vif: draw one figure. Shared input and theme helpers are in publication/scripts/plots.R.
draw_panel <- function() {
    a<-tab(file.path(run,"prepared/environment_design.tsv"))
    plot(c(3,5,10),a$max_vif[a$unit=="group"],type="b",ylim=c(0,max(5,a$max_vif)*1.15),pch=16,col=palette[1],
         xlab="Number of SV PCs",ylab="Maximum VIF",xaxt="n")
    axis(1,c(3,5,10)); lines(c(3,5,10),a$max_vif[a$unit=="individual"],type="b",pch=17,col=palette[4])
    abline(h=5,lty=2,col=grey); legend("topleft",c("Group","Individual"),pch=c(16,17),col=palette[c(1,4)],bty="n")
    ttl("Design collinearity")
  }
