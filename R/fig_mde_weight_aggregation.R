# =============================================================================
# fig_mde_weight_aggregation.R  --  weight vs NORMALIZED checkability under
# different weighting schemes. x = MDE_g / tolerance_g = MDE_g * a_g / theta*
# (theta* = 0.10); y = cohort weight W_g. Testable cohorts only.
#
# Each cohort's break-even tolerance is theta*/a_g, which differs by cohort AND
# by scheme because the accumulation factor a_g depends on the post-treatment
# window and the baseline. Dividing MDE by that tolerance puts every cohort on a
# common scale: the single reference line at ratio = 1 is the theta* = 0.10
# break-even for ALL of them, so "U(0.10) = 1.000" reads directly as every point
# sitting to the RIGHT of the line (underpowered). A second line at ratio = 0.5
# marks the stricter theta* = 0.05 break-even.
#
# a_g by scheme (mirrors R/d9_aggregation_U.R):
#   CS simple / cohort(group):   a_g = mean(post) - (g-1) = (post_g+1)/2
#   CS event study (overall):    a_g = ES-weighted mean of (e+1)
#   Stacked (both specs, deck):  a_g = T/2 = 10.5 (pre-average baseline)
#   Cengiz +/-4 (droppers):      a_g = 4.5
#
# SAMPLES: CS and Cengiz are droppers (never-treated controls); stacked is deck
# (non-changer; the ebal decomposition exists only on deck). Stacked MDE is the
# unweighted-spec pre-trend MDE (checkability ~shared across the two specs).
# =============================================================================
OUT<-Sys.getenv("DIDREP_OUT",unset="output"); FIG<-Sys.getenv("DIDREP_FIG",unset="figures")
suppressMessages({library(ggplot2); library(ggrepel)})
TH<-0.10

# ---- CS (never-treated, droppers) under the did::aggte aggregations ----------
d<-read.csv(file.path(OUT,"d6_round6_mde.csv"),stringsAsFactors=FALSE)
cs<-d[d$sample=="droppers" & d$estimator=="CS-NT",]; cs$MDE<-suppressWarnings(as.numeric(cs$MDE))
cs<-cs[order(cs$cohort),]; g<-cs$cohort; n<-cs$n_g; post<-cs$post_g; Tcal<-2020; gmin<-min(g); E<-Tcal-gmin+1
Wsimple<-(n*post)/sum(n*post); Wcohort<-n/sum(n)
a_s<-(g+Tcal)/2-(g-1)                                              # simple / group a_g
Wes<-numeric(length(g)); a_e<-numeric(length(g))                  # event-study overall
for(i in seq_along(g)){ num<-0; W<-0
  for(e in 0:(Tcal-g[i])){ den<-sum(n[g+e<=Tcal]); w<-(1/E)*n[i]/den; W<-W+w; num<-num+w*(e+1) }
  Wes[i]<-W; a_e[i]<-num/W }
csL<-rbind(
  data.frame(cohort=g,MDE=cs$MDE,W=Wsimple,a=a_s,series="CS: simple",         grp="CS"),
  data.frame(cohort=g,MDE=cs$MDE,W=Wcohort,a=a_s,series="CS: cohort (group)", grp="CS"),
  data.frame(cohort=g,MDE=cs$MDE,W=Wes,    a=a_e,series="CS: event study",    grp="CS"))

# ---- Stacked (interactive FE, deck) under both decomposition specs (a_g=10.5)-
sm<-d[d$sample=="deck" & d$estimator=="stacked",]; sm$MDE<-suppressWarnings(as.numeric(sm$MDE))
uw<-read.csv(file.path(OUT,"fwl_decomp_unweighted.csv")); wt<-read.csv(file.path(OUT,"fwl_decomp_weighted.csv"))
stk<-function(fw,lab){ m<-merge(sm[,c("cohort","MDE")],fw[,c("stack","w_s")],by.x="cohort",by.y="stack")
  m<-m[is.finite(m$MDE) & m$w_s>0,]; data.frame(cohort=m$cohort,MDE=m$MDE,W=m$w_s,a=10.5,series=lab,grp="Stacked") }
stL<-rbind(stk(uw,"Stacked: unweighted"), stk(wt,"Stacked: weighted (ebal)"))

# ---- Cengiz +/-4 windowed stack (never-treated, droppers; a_g=4.5) -----------
cz<-d[d$sample=="droppers" & d$estimator=="Cengiz",]; cz$MDE<-suppressWarnings(as.numeric(cz$MDE))
cz<-cz[is.finite(cz$MDE) & cz$weight>0,]
czL<-data.frame(cohort=cz$cohort,MDE=cz$MDE,W=cz$weight,a=cz$a_g,series="Cengiz +/-4 (NT)",grp="Cengiz")

lev<-c("CS: simple","CS: cohort (group)","CS: event study","Stacked: unweighted","Stacked: weighted (ebal)","Cengiz +/-4 (NT)")
agg<-rbind(csL,stL,czL); agg<-agg[is.finite(agg$MDE),]
agg$ratio<-agg$MDE*agg$a/TH                                       # MDE / tolerance at theta*=0.10
agg$series<-factor(agg$series,levels=lev)
# one cohort label per (cohort, estimator), at the top point of each connector
lab<-do.call(rbind,lapply(split(agg,interaction(agg$cohort,agg$grp,drop=TRUE)),function(s) s[which.max(s$W),]))

pal<-c("CS: simple"="#0072B2","CS: cohort (group)"="#56B4E9","CS: event study"="#009E73",
       "Stacked: unweighted"="#D55E00","Stacked: weighted (ebal)"="#CC79A7","Cengiz +/-4 (NT)"="#E69F00")
shp<-c("CS: simple"=16,"CS: cohort (group)"=15,"CS: event study"=17,
       "Stacked: unweighted"=18,"Stacked: weighted (ebal)"=8,"Cengiz +/-4 (NT)"=4)

p<-ggplot(agg,aes(ratio,W))+
  geom_vline(xintercept=1,linetype="dashed",color="grey20")+
  geom_vline(xintercept=0.5,linetype="dotted",color="grey55")+
  annotate("text",x=1,y=max(agg$W)*1.04,label="break-even  theta*=0.10",angle=90,hjust=1,vjust=-0.4,size=3,color="grey20")+
  annotate("text",x=0.5,y=max(agg$W)*1.04,label="theta*=0.05",angle=90,hjust=1,vjust=1.3,size=3,color="grey55")+
  geom_line(aes(group=interaction(cohort,grp)),color="grey80",linewidth=0.4)+
  geom_point(aes(color=series,shape=series),size=3.2)+
  geom_text_repel(data=lab,aes(x=ratio,y=W,label=cohort),inherit.aes=FALSE,size=2.8,color="grey25",
                  seed=1,box.padding=0.35,min.segment.length=0,segment.color="grey70",segment.size=0.3,max.overlaps=Inf)+
  scale_x_log10(breaks=c(0.5,1,2,5,10,20,50,100),labels=c("0.5","1","2","5","10","20","50","100"))+
  scale_y_continuous(expand=expansion(mult=c(0.04,0.11)))+
  scale_color_manual(values=pal,name=NULL)+scale_shape_manual(values=shp,name=NULL)+
  labs(x="Log MDE/Tolerance", y="Cohort Aggregation Weight")+
  theme_minimal(base_size=12)+
  theme(legend.position="top",panel.grid.minor=element_blank(),legend.text=element_text(size=9))+
  guides(color=guide_legend(nrow=2),shape=guide_legend(nrow=2))

ggsave(file.path(FIG,"fig_mde_weight_aggregation.pdf"),p,width=8.8,height=5.8,device=cairo_pdf)
ggsave(file.path(FIG,"fig_mde_weight_aggregation.png"),p,width=8.8,height=5.8,dpi=200)
file.copy(file.path(FIG,"fig_mde_weight_aggregation.png"),file.path(OUT,"fig_mde_weight_aggregation.png"),overwrite=TRUE)
cat("Wrote figures/fig_mde_weight_aggregation.{pdf,png}\n")
print(agg[order(agg$cohort,agg$series),c("cohort","series","MDE","a","ratio","W")],row.names=FALSE)
