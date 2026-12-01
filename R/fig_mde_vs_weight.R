# =============================================================================
# fig_mde_vs_weight.R  --  MDE vs aggregation weight, all estimators on one plot
# (companion to the analytic-sweep figures). x = each estimator's cohort
# aggregation weight W_g; y = minimum detectable pre-trend slope MDE_g (WCR, log);
# color+shape = estimator. Dotted lines mark the break-even tolerance
# deltabar = theta*/a_g. Atoms with MDE = infinity (untestable) are shown hollow
# in a top strip. Droppers sample. Reads the round-6 numbers of record.
# =============================================================================
OUT<-Sys.getenv("DIDREP_OUT",unset="output"); FIG<-Sys.getenv("DIDREP_FIG",unset="figures")
suppressMessages(library(ggplot2))

d<-read.csv(file.path(OUT,"d6_round6_mde.csv"),stringsAsFactors=FALSE)
d<-d[d$sample=="droppers",]
d$MDE<-suppressWarnings(as.numeric(d$MDE))               # "Inf" -> Inf
ests<-c("CS-NT","CS-NYT","imputation","stacked","Cengiz")
labs5<-c("CS, never-treated","CS, not-yet-treated","Imputation (BJS)","Stacked (interactive FE)","Cengiz $\\pm$4")
labs5<-c("CS, never-treated","CS, not-yet-treated","Imputation (BJS)","Stacked (interactive FE)","Cengiz +/-4")
d<-d[d$estimator %in% ests & d$weight>0,]                # drop weight-0 (non-atom) cohorts
d$estimator<-factor(d$estimator,levels=ests,labels=labs5)
d$testable<-is.finite(d$MDE)

# break-even tolerance: deltabar = theta*/a_g, a_g = 10.5 (full-panel pre-average
# baseline: mean(post)-mean(pre) = T/2). This is the LARGEST a_g among the
# estimators, hence the lowest (most generous) break-even -- any atom above it is
# underpowered under every estimator's accumulation convention.
ag<-10.5; be<-c(`0.10`=0.10/ag, `0.05`=0.05/ag)

# untestable atoms (MDE = Inf) parked in a top strip
ytop<-1.45; d$y<-ifelse(d$testable, d$MDE, ytop)
xmax<-max(d$weight)*1.02

pal<-setNames(c("#0072B2","#56B4E9","#009E73","#D55E00","#CC79A7"),labs5)
shp<-setNames(c(21,24,22,23,25),labs5)                  # fillable shapes (open vs filled)

p<-ggplot(d,aes(weight,y,color=estimator,shape=estimator))+
  # top strip for untestable atoms
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=ytop/1.22,ymax=ytop*1.17,fill="grey93",color=NA)+
  annotate("text",x=xmax,y=ytop*1.14,label="MDE = infinity  (untestable: pre_g<2 or one treated city)",
           hjust=1,vjust=1,size=3,color="grey40")+
  # break-even tolerance lines
  geom_hline(yintercept=be[["0.10"]],linetype="dotted",color="grey25")+
  geom_hline(yintercept=be[["0.05"]],linetype="dotted",color="grey45")+
  annotate("text",x=xmax,y=be[["0.10"]]*1.17,label="break-even  theta*=0.10  (a_g=10.5)",hjust=1,size=3,color="grey25")+
  annotate("text",x=xmax,y=be[["0.05"]]/1.17,label="theta*=0.05",hjust=1,vjust=1,size=3,color="grey45")+
  # atoms: testable filled, untestable hollow (white fill)
  geom_point(data=subset(d, testable),  aes(fill=estimator), size=3.2, stroke=0.5)+
  geom_point(data=subset(d,!testable),  fill="white",        size=3.2, stroke=0.9)+
  scale_y_log10(breaks=c(0.005,0.01,0.02,0.05,0.1,0.2,0.5,1.0),
                labels=c("0.005","0.01","0.02","0.05","0.10","0.20","0.50","1.00"))+
  scale_color_manual(values=pal,name=NULL)+scale_fill_manual(values=pal,name=NULL,guide="none")+
  scale_shape_manual(values=shp,name=NULL)+
  labs(x="Cohort aggregation weight  W_g",
       y="Minimum detectable pre-trend slope  MDE_g  (WCR, log)")+
  theme_minimal(base_size=12)+
  theme(legend.position="top",panel.grid.minor=element_blank(),
        legend.text=element_text(size=10))+
  guides(color=guide_legend(nrow=1,override.aes=list(fill=pal)))

ggsave(file.path(FIG,"fig_mde_vs_weight.pdf"),p,width=9,height=5.6,device=cairo_pdf)
ggsave(file.path(FIG,"fig_mde_vs_weight.png"),p,width=9,height=5.6,dpi=200)
file.copy(file.path(FIG,"fig_mde_vs_weight.png"),file.path(OUT,"fig_mde_vs_weight.png"),overwrite=TRUE)
cat("Wrote figures/fig_mde_vs_weight.{pdf,png}\n")
cat(sprintf("break-even: theta*=0.10 -> %.4f ; theta*=0.05 -> %.4f (a_g=10.5)\n",be[["0.10"]],be[["0.05"]]))
cat(sprintf("testable atoms: %d ; untestable atoms: %d\n",sum(d$testable),sum(!d$testable)))
