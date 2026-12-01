# =============================================================================
# fig_mde_weight_aggregation.R  --  MDE vs aggregation weight, varying the
# did::aggte aggregation choice (not the control group). Callaway--Sant'Anna
# (never-treated), droppers sample, TESTABLE cohorts only. x = cohort weight W_g
# under each aggregation; y = MDE_g (WCR, log). Because MDE_g is a per-cohort
# quantity, changing the aggregation moves a cohort HORIZONTALLY only -- the
# figure shows weight being reshuffled across cohorts of fixed checkability.
#
# Aggregations (did::aggte defaults; weight formulas mirror R/d9_aggregation_U.R):
#   Simple           w_{g,t} propto n_g on every post cell  -> W_g propto n_g*post_g
#   Cohort (group)   W_g = P(G=g) = n_g / sum n_g
#   Event study      overall dynamic; equals Calendar overall on a balanced tail
#                    (identical denominators under t = T-e), so shown as one series.
# Untestable cohorts (MDE = infinity) are omitted by design -- reported in text.
# =============================================================================
OUT<-Sys.getenv("DIDREP_OUT",unset="output"); FIG<-Sys.getenv("DIDREP_FIG",unset="figures")
suppressMessages(library(ggplot2))

d<-read.csv(file.path(OUT,"d6_round6_mde.csv"),stringsAsFactors=FALSE)
d<-d[d$sample=="droppers" & d$estimator=="CS-NT",]
d$MDE<-suppressWarnings(as.numeric(d$MDE)); d<-d[order(d$cohort),]
g<-d$cohort; n<-d$n_g; post<-d$post_g; Tcal<-2020; gmin<-min(g)

Wsimple<-(n*post)/sum(n*post)                      # simple:  propto n_g per post cell
Wcohort<-n/sum(n)                                  # group:   P(G=g)
E<-Tcal-gmin+1                                     # event study overall (= calendar)
Wes<-sapply(seq_along(g),function(i){ s<-0
  for(e in 0:(Tcal-g[i])){ den<-sum(n[g+e<=Tcal]); s<-s+(1/E)*n[i]/den }; s })

aggn<-c("Simple","Cohort (group)","Event study (= Calendar)")
agg<-data.frame(cohort=rep(g,3), MDE=rep(d$MDE,3),
  aggregation=factor(rep(aggn,each=length(g)),levels=aggn), W=c(Wsimple,Wcohort,Wes))
agg<-agg[is.finite(agg$MDE),]                      # TESTABLE cohorts only (2002/2009/2013/2017)

# break-even tolerance: deltabar = theta*/a_g at a_g = 10.5 (full-panel, the most
# generous break-even; CS's own a_g are smaller, so its thresholds sit higher --
# every point here is underpowered under any convention).
ag<-10.5; be10<-0.10/ag; be05<-0.05/ag
lab<-aggregate(W~cohort,agg,min); lab$MDE<-d$MDE[match(lab$cohort,d$cohort)]  # left (event-study) end

pal<-c("Simple"="#0072B2","Cohort (group)"="#D55E00","Event study (= Calendar)"="#009E73")
shp<-c("Simple"=16,"Cohort (group)"=15,"Event study (= Calendar)"=17)

p<-ggplot(agg,aes(MDE,W))+
  geom_vline(xintercept=be10,linetype="dotted",color="grey25")+
  geom_vline(xintercept=be05,linetype="dotted",color="grey45")+
  annotate("text",x=be10,y=max(agg$W)*1.03,label="break-even  theta*=0.10  (a_g=10.5)",angle=90,hjust=1,vjust=-0.4,size=3,color="grey25")+
  annotate("text",x=be05,y=max(agg$W)*1.03,label="theta*=0.05",angle=90,hjust=1,vjust=1.3,size=3,color="grey45")+
  geom_line(aes(group=cohort),color="grey80",linewidth=0.4)+            # weight range per cohort
  geom_point(aes(color=aggregation,shape=aggregation),size=3.4)+
  geom_text(data=lab,aes(x=MDE,y=W,label=cohort),vjust=1.7,size=3,color="grey30")+
  scale_x_log10(breaks=c(0.005,0.01,0.02,0.05,0.1,0.2,0.5,1.0),
                labels=c("0.005","0.01","0.02","0.05","0.10","0.20","0.50","1.00"))+
  scale_y_continuous(expand=expansion(mult=c(0.09,0.06)))+
  scale_color_manual(values=pal,name=NULL)+scale_shape_manual(values=shp,name=NULL)+
  labs(x="Minimum detectable pre-trend slope  MDE_g  (WCR, log)",
       y="Cohort aggregation weight  W_g")+
  theme_minimal(base_size=12)+
  theme(legend.position="top",panel.grid.minor=element_blank(),legend.text=element_text(size=10))

ggsave(file.path(FIG,"fig_mde_weight_aggregation.pdf"),p,width=8.5,height=5.4,device=cairo_pdf)
ggsave(file.path(FIG,"fig_mde_weight_aggregation.png"),p,width=8.5,height=5.4,dpi=200)
file.copy(file.path(FIG,"fig_mde_weight_aggregation.png"),file.path(OUT,"fig_mde_weight_aggregation.png"),overwrite=TRUE)
cat("Wrote figures/fig_mde_weight_aggregation.{pdf,png}\n")
cat("CS-NT testable cohort weights by aggregation:\n"); print(reshape(agg[,c("cohort","aggregation","W")],idvar="cohort",timevar="aggregation",direction="wide"),row.names=FALSE)
