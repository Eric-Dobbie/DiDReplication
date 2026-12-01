# =============================================================================
# fig_mde_weight_aggregation.R  --  weight vs checkability under different
# WEIGHTING schemes. y = cohort weight W_g; x = MDE_g (WCR, log). Testable
# cohorts only (untestable cohorts are reported in the text). Break-even
# tolerance is the vertical dotted line deltabar = theta*/a_g (a_g = 10.5).
#
# Five series:
#   CS (Callaway--Sant'Anna, never-treated, DROPPERS) under three did::aggte
#   aggregations -- simple, cohort/group (the package default), event-study
#   overall (= calendar overall on the balanced tail); and
#   Stacked (interactive FE, DECK) under BOTH decomposition specifications --
#   unweighted (R2) and entropy-balancing-weighted (ebal) variance shares.
#
# SAMPLE NOTE: CS is the droppers sample; stacked is deck, because the weighted
# (ebal) FWL decomposition exists only on deck (fwl_decomp_weighted.csv). The
# MDE shown for both stacked specs is the unweighted-spec pre-trend MDE (one is
# computed; checkability is a design property, ~shared across the two specs).
# Weight formulas for CS mirror R/d9_aggregation_U.R.
# =============================================================================
OUT<-Sys.getenv("DIDREP_OUT",unset="output"); FIG<-Sys.getenv("DIDREP_FIG",unset="figures")
suppressMessages(library(ggplot2))

# ---- CS (never-treated, droppers) under the did::aggte aggregations ----------
d<-read.csv(file.path(OUT,"d6_round6_mde.csv"),stringsAsFactors=FALSE)
cs<-d[d$sample=="droppers" & d$estimator=="CS-NT",]; cs$MDE<-suppressWarnings(as.numeric(cs$MDE))
cs<-cs[order(cs$cohort),]; g<-cs$cohort; n<-cs$n_g; post<-cs$post_g; Tcal<-2020; gmin<-min(g)
Wsimple<-(n*post)/sum(n*post); Wcohort<-n/sum(n); E<-Tcal-gmin+1
Wes<-sapply(seq_along(g),function(i){ s<-0
  for(e in 0:(Tcal-g[i])){ den<-sum(n[g+e<=Tcal]); s<-s+(1/E)*n[i]/den }; s })
csL<-rbind(
  data.frame(cohort=g,MDE=cs$MDE,W=Wsimple,series="CS: simple",            grp="CS"),
  data.frame(cohort=g,MDE=cs$MDE,W=Wcohort,series="CS: cohort (group)",    grp="CS"),
  data.frame(cohort=g,MDE=cs$MDE,W=Wes,    series="CS: event study",       grp="CS"))

# ---- Stacked (interactive FE, deck) under both decomposition specs -----------
sm<-d[d$sample=="deck" & d$estimator=="stacked",]; sm$MDE<-suppressWarnings(as.numeric(sm$MDE))
uw<-read.csv(file.path(OUT,"fwl_decomp_unweighted.csv")); wt<-read.csv(file.path(OUT,"fwl_decomp_weighted.csv"))
stk<-function(fw,lab){ m<-merge(sm[,c("cohort","MDE")],fw[,c("stack","w_s")],by.x="cohort",by.y="stack")
  m<-m[is.finite(m$MDE) & m$w_s>0,]; data.frame(cohort=m$cohort,MDE=m$MDE,W=m$w_s,series=lab,grp="Stacked") }
stL<-rbind(stk(uw,"Stacked: unweighted"), stk(wt,"Stacked: weighted (ebal)"))

# ---- Cengiz +/-4 windowed stack (never-treated controls, droppers) -----------
# Single implied weighting (variance shares); uses never-treated controls, so its
# per-cohort MDEs equal CS's. Droppers (no weighted/unweighted split, so no deck
# dependence). Testable droppers cohorts: 2009, 2013.
cz<-d[d$sample=="droppers" & d$estimator=="Cengiz",]; cz$MDE<-suppressWarnings(as.numeric(cz$MDE))
cz<-cz[is.finite(cz$MDE) & cz$weight>0,]
czL<-data.frame(cohort=cz$cohort,MDE=cz$MDE,W=cz$weight,series="Cengiz +/-4 (NT)",grp="Cengiz")

lev<-c("CS: simple","CS: cohort (group)","CS: event study","Stacked: unweighted","Stacked: weighted (ebal)","Cengiz +/-4 (NT)")
agg<-rbind(csL,stL,czL); agg<-agg[is.finite(agg$MDE),]; agg$series<-factor(agg$series,levels=lev)

# break-even tolerance (vertical): deltabar = theta*/a_g, a_g = 10.5 (= stacked's
# actual full-panel a_g; also the most generous break-even, so every point here
# -- CS included -- is underpowered under any convention).
ag<-10.5; be10<-0.10/ag; be05<-0.05/ag
# cohort labels: 2009 at the TOP of its cluster (its range is high + separated),
# the rest at their distinct bottoms, to avoid the overlapping mid-band.
pick<-function(cc,fn){ s<-agg[agg$cohort==cc,]; s[fn(s$W),] }
lab_top<-pick(2009,which.max)
lab_bot<-do.call(rbind,lapply(c(2002,2013,2017,2018),function(cc) pick(cc,which.min)))

pal<-c("CS: simple"="#0072B2","CS: cohort (group)"="#56B4E9","CS: event study"="#009E73",
       "Stacked: unweighted"="#D55E00","Stacked: weighted (ebal)"="#CC79A7","Cengiz +/-4 (NT)"="#E69F00")
shp<-c("CS: simple"=16,"CS: cohort (group)"=15,"CS: event study"=17,
       "Stacked: unweighted"=18,"Stacked: weighted (ebal)"=8,"Cengiz +/-4 (NT)"=4)

p<-ggplot(agg,aes(MDE,W))+
  geom_vline(xintercept=be10,linetype="dotted",color="grey25")+
  geom_vline(xintercept=be05,linetype="dotted",color="grey45")+
  annotate("text",x=be10,y=max(agg$W)*1.03,label="break-even  theta*=0.10  (a_g=10.5)",angle=90,hjust=1,vjust=-0.4,size=3,color="grey25")+
  annotate("text",x=be05,y=max(agg$W)*1.03,label="theta*=0.05",angle=90,hjust=1,vjust=1.3,size=3,color="grey45")+
  geom_line(aes(group=interaction(cohort,grp)),color="grey80",linewidth=0.4)+
  geom_point(aes(color=series,shape=series),size=3.2)+
  geom_text(data=lab_top,aes(x=MDE,y=W,label=cohort),vjust=-1.0,size=2.9,color="grey35")+
  geom_text(data=lab_bot,aes(x=MDE,y=W,label=cohort),vjust=1.8,size=2.9,color="grey35")+
  scale_x_log10(breaks=c(0.005,0.01,0.02,0.05,0.1,0.2,0.5,1.0),
                labels=c("0.005","0.01","0.02","0.05","0.10","0.20","0.50","1.00"))+
  scale_y_continuous(expand=expansion(mult=c(0.10,0.06)))+
  scale_color_manual(values=pal,name=NULL)+scale_shape_manual(values=shp,name=NULL)+
  labs(x="Minimum detectable pre-trend slope  MDE_g  (WCR, log)",
       y="Cohort aggregation weight  W_g")+
  theme_minimal(base_size=12)+
  theme(legend.position="top",panel.grid.minor=element_blank(),legend.text=element_text(size=9))+
  guides(color=guide_legend(nrow=2),shape=guide_legend(nrow=2))

ggsave(file.path(FIG,"fig_mde_weight_aggregation.pdf"),p,width=8.6,height=5.8,device=cairo_pdf)
ggsave(file.path(FIG,"fig_mde_weight_aggregation.png"),p,width=8.6,height=5.8,dpi=200)
file.copy(file.path(FIG,"fig_mde_weight_aggregation.png"),file.path(OUT,"fig_mde_weight_aggregation.png"),overwrite=TRUE)
cat("Wrote figures/fig_mde_weight_aggregation.{pdf,png}\n")
print(agg[order(agg$cohort,agg$series),],row.names=FALSE)
